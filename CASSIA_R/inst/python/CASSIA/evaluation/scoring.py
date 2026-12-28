"""
Scoring functions for CASSIA cell type annotations.

This module provides functions for evaluating and scoring cell type
annotation results using LLM-based quality assessment.
"""

import re
import os
import json
import threading
import pandas as pd
from concurrent.futures import ThreadPoolExecutor, as_completed

# Import dependencies
try:
    from CASSIA.core.llm_utils import call_llm
except ImportError:
    try:
        from ..core.llm_utils import call_llm
    except ImportError:
        from llm_utils import call_llm

try:
    from CASSIA.core.progress_tracker import BatchProgressTracker
except ImportError:
    try:
        from ..core.progress_tracker import BatchProgressTracker
    except ImportError:
        from progress_tracker import BatchProgressTracker

try:
    from CASSIA.core.model_settings import get_agent_default
except ImportError:
    try:
        from ..core.model_settings import get_agent_default
    except ImportError:
        from model_settings import get_agent_default

try:
    from CASSIA.core.utils import get_column_value, MARKER_COLUMN_OPTIONS, HISTORY_COLUMN_OPTIONS, CLUSTER_ID_COLUMN_OPTIONS
except ImportError:
    try:
        from ..core.utils import get_column_value, MARKER_COLUMN_OPTIONS, HISTORY_COLUMN_OPTIONS, CLUSTER_ID_COLUMN_OPTIONS
    except ImportError:
        from utils import get_column_value, MARKER_COLUMN_OPTIONS, HISTORY_COLUMN_OPTIONS, CLUSTER_ID_COLUMN_OPTIONS


def get_conversation_history_from_json(conversations_data, cluster_name):
    """
    Get conversation history for a cluster from the JSON conversations data.

    Args:
        conversations_data (dict): Loaded JSON data with cluster conversations
        cluster_name (str): The cluster ID to look up

    Returns:
        str: Formatted conversation history string for scoring
    """
    if not conversations_data or cluster_name not in conversations_data:
        return ""

    cluster_conv = conversations_data[cluster_name]
    history_parts = []

    # Get annotations and validations
    annotations = cluster_conv.get('annotations', [])
    validations = cluster_conv.get('validations', [])

    # Interleave annotations and validations
    for i, ann in enumerate(annotations):
        history_parts.append(f"=== Annotation Attempt {i+1} ===\n{ann}")
        if i < len(validations):
            history_parts.append(f"=== Validation {i+1} ===\n{validations[i]}")

    # Add formatting if present
    if cluster_conv.get('formatting'):
        history_parts.append(f"=== Formatting ===\n{cluster_conv['formatting']}")

    return "\n\n".join(history_parts)


def prompt_creator_score(major_cluster_info, marker, annotation_history):
    """
    Create a prompt for scoring cell type annotations.

    Args:
        major_cluster_info (str): Information about species and tissue
        marker (str): Comma-separated list of marker genes
        annotation_history (str): History of annotation conversation

    Returns:
        str: Formatted prompt for the scoring LLM
    """
    prompt = f"""
        You are an expert in single-cell annotation analysis. Your task is to evaluate and rate single-cell annotation results, focusing on their correctness and ability to capture the overall picture of the data. You will provide a score from 0 to 100 and justify your rating.

Here are the single-cell annotation results to evaluate:



<marker>
{marker}
</marker>

<Cluster Origin>
{major_cluster_info}
</Cluster Origin>

<annotation_history>
{annotation_history}
</annotation_history>

Carefully analyze these results, paying particular attention to the following aspects:
1. Correctness of the annotations
2. Balanced consideration of multiple markers rather than over-focusing on a specific one
3. Ability to capture the general picture of the cell populations

When evaluating, consider:
- Are the annotations scientifically accurate?
- Is there a good balance in the use of different markers?
- Does the annotation provide a comprehensive view of the cell types present?
- Are there any obvious misclassifications or oversights?
- Did it consider the rank of the marker? marker appear first is more important.

Provide your analysis in the following format:
1. Start with a <reasoning> tag, where you explain your evaluation of the annotation results. Discuss the strengths and weaknesses you've identified, referring to specific examples from the results where possible.
2. After your reasoning, use a <score> tag to provide a numerical score from 0 to 100, where 0 represents completely incorrect or unusable results, and 100 represents perfect annotation that captures all aspects of the data correctly.

Your response should look like this:

<reasoning>
[Your detailed analysis and justification here]
</reasoning>

<score>[Your numerical score between 0 and 100]</score>

Remember, the focus is on correctness and the ability to see the general picture, rather than the structure of the results. Be critical but fair in your assessment.
    """
    return prompt


def extract_score_and_reasoning(text):
    """
    Extract both score and reasoning from annotation text.

    Args:
        text (str): Text containing score and reasoning between XML-like tags

    Returns:
        tuple: (score, reasoning_text) where score is int or None and reasoning_text is str or None

    Example:
        >>> score, reasoning = extract_score_and_reasoning("<reasoning>Good analysis</reasoning><score>85</score>")
        >>> print(f"Score: {score}, Reasoning: {reasoning[:20]}...")
        Score: 85, Reasoning: Good analysis...
    """
    try:
        # Initialize results
        score = None
        reasoning = None

        # Extract score - try multiple patterns
        score_patterns = [
            r'<score>\s*(\d+)\s*</score>',  # Original format (allows surrounding whitespace/newlines)
            r'Score:\s*(\d+)',              # "Score: 85"
            r'score:\s*(\d+)',              # "score: 85"
            r'(\d+)/100',                   # "85/100"
            r'(\d+)\s*out\s*of\s*100',      # "85 out of 100"
            r'rating.*?(\d+)',              # "rating of 85"
            r'(\d+)%'                       # "85%"
        ]

        for pattern in score_patterns:
            for score_match in re.finditer(pattern, text, re.IGNORECASE):
                candidate = int(score_match.group(1))
                if 0 <= candidate <= 100:
                    score = candidate
                    break
            if score is not None:
                break

        # Extract reasoning - try multiple patterns
        reasoning_patterns = [
            r'<reasoning>(.*?)</reasoning>',  # Original format
            r'Reasoning:\s*(.*?)(?=Score:|$)',  # "Reasoning: ..." until "Score:" or end
            r'reasoning:\s*(.*?)(?=score:|$)',  # lowercase version
            r'Analysis:\s*(.*?)(?=Score:|$)',   # "Analysis: ..."
            r'Evaluation:\s*(.*?)(?=Score:|$)' # "Evaluation: ..."
        ]

        for pattern in reasoning_patterns:
            reasoning_match = re.search(pattern, text, re.DOTALL | re.IGNORECASE)
            if reasoning_match:
                reasoning = reasoning_match.group(1).strip()
                break

        # If no specific reasoning found, use the entire text as reasoning
        if reasoning is None and text.strip():
            reasoning = text.strip()

        return score, reasoning

    except Exception as e:
        print(f"Error extracting data: {str(e)}")
        return None, None


def score_single_analysis(major_cluster_info, marker, annotation_history, model="anthropic/claude-sonnet-5.6", provider="openrouter", temperature=0.0, reasoning=None):
    """
    Score a single cell type annotation analysis.

    Args:
        major_cluster_info (str): Information about species and tissue
        marker (str): Comma-separated list of marker genes
        annotation_history (str): History of annotation conversation
        model (str): Model to use (e.g., "gpt-6.1-terra" for OpenAI or "claude-sonnet-5-6" for Anthropic)
        provider (str): AI provider to use ('openai', 'anthropic', or 'openrouter')
        temperature (float): Sampling temperature for scoring (default: 0.0)
        reasoning (str, optional): Reasoning effort level ("low", "medium", "high").
            Controls how much the model "thinks" before responding.

    Returns:
        tuple: (score, reasoning) where score is int and reasoning is str
    """
    prompt = prompt_creator_score(major_cluster_info, marker, annotation_history)

    # Normalize reasoning to dict format if provided as string
    reasoning_param = None
    if reasoning:
        reasoning_param = {"effort": reasoning} if isinstance(reasoning, str) else reasoning

    # Add explicit max_tokens to ensure responses aren't truncated
    response = call_llm(
        prompt=prompt,
        provider=provider,
        model=model,
        temperature=temperature,
        max_tokens=4096,  # Maximum tokens allowed for most models
        reasoning=reasoning_param
    )

    score, reasoning_text = extract_score_and_reasoning(response)
    return score, reasoning_text


def _get_task_name(row):
    """
    Get a task name from a row for progress tracking.

    Args:
        row: pandas Series row

    Returns:
        str: Task name (cluster ID or row number)
    """
    for col in CLUSTER_ID_COLUMN_OPTIONS:
        if col in row.index:
            return str(row[col])
    return f"Row {row.name + 1}"


def process_single_row(row_data, model="anthropic/claude-sonnet-5.6", provider="openrouter", conversations_data=None, temperature=0.0, reasoning=None):
    """
    Process a single row of data for scoring.

    Args:
        row_data (tuple): (idx, row) containing index and row data
        model (str): Model to use
        provider (str): AI provider to use ('openai', 'anthropic', or 'openrouter')
        conversations_data (dict): Loaded JSON conversations data (optional)
        reasoning (str, optional): Reasoning effort level ("low", "medium", "high").

    Returns:
        tuple: (idx, score, reasoning)
    """
    idx, row = row_data

    try:
        major_cluster_info = f"{row['Species']} {row['Tissue']}"

        # Get marker using helper function
        marker = get_column_value(row, MARKER_COLUMN_OPTIONS)

        # Get annotation history - prefer JSON if available
        cluster_name = get_column_value(row, CLUSTER_ID_COLUMN_OPTIONS, default=None)
        if conversations_data and cluster_name:
            annotation_history = get_conversation_history_from_json(conversations_data, str(cluster_name))
        else:
            # Fallback to CSV column for backward compatibility
            annotation_history = get_column_value(row, HISTORY_COLUMN_OPTIONS, default="")

        # Try up to 3 times for a valid score if we get None
        score, reasoning_text = None, None
        max_retries_for_none = 3
        retry_count = 0

        while score is None and retry_count < max_retries_for_none:
            score, reasoning_text = score_single_analysis(
                major_cluster_info,
                marker,
                annotation_history,
                model=model,
                provider=provider,
                temperature=temperature,
                reasoning=reasoning
            )

            if score is not None:
                break

            retry_count += 1

        return (idx, score, reasoning_text)

    except Exception as e:
        return (idx, None, f"Error: {str(e)}")


def _generate_scored_report(results, output_file, conversations_data):
    """Restore annotation history from the companion JSON for the scored HTML."""
    try:
        try:
            from CASSIA.reports.generate_batch_report import (
                generate_batch_html_report_from_data,
                parse_conversation_history,
            )
        except ImportError:
            from ..reports.generate_batch_report import (
                generate_batch_html_report_from_data,
                parse_conversation_history,
            )

        rows_data = results.to_dict('records')
        for row in rows_data:
            cluster_id = next(
                (str(row[column]) for column in CLUSTER_ID_COLUMN_OPTIONS if column in row),
                None,
            )
            history = (conversations_data or {}).get(cluster_id) if cluster_id else None
            if history is None:
                history = row.get('Conversation History', '')
            sections = parse_conversation_history(history)

            scoring_reason = row.get('Scoring_Reasoning')
            if isinstance(scoring_reason, str) and scoring_reason.strip():
                sections['scoring'] = scoring_reason
            row['Conversation History'] = sections

        report_output_path = os.path.splitext(output_file)[0] + '_report.html'
        generate_batch_html_report_from_data(
            rows=rows_data,
            output_path=report_output_path,
            report_title="CASSIA Scored Analysis Report",
        )
        print(f"HTML report generated: {report_output_path}")
    except Exception as e:
        print(f"Warning: Could not generate HTML report: {e}")


def runCASSIA_score_batch(input_file, output_file=None, max_workers=4, model=None, temperature=None, provider="openrouter", max_retries=1, generate_report=True, conversations_json_path=None, reasoning=None):
    """
    Run scoring on a batch of cell type annotations with progress tracking.

    Args:
        input_file (str): Path to input CSV file (with or without .csv extension)
        output_file (str, optional): Path to output CSV file (with or without .csv extension)
        max_workers (int): Maximum number of parallel workers
        model (str): Model to use (default: uses agent default from model_settings)
        temperature (float): Temperature for sampling (default: uses agent default from model_settings)
        provider (str): AI provider to use ('openai', 'anthropic', or 'openrouter')
        max_retries (int): Maximum number of retries for failed analyses
        generate_report (bool): Whether to generate HTML report (default True, set False when called from pipeline)
        conversations_json_path (str, optional): Path to JSON file with conversation histories
        reasoning (str, optional): Reasoning effort level ("low", "medium", "high").
            Controls how much the model "thinks" before responding.

    Returns:
        pd.DataFrame: Results DataFrame with scores
    """
    # Add .csv extension if not present
    if not input_file.lower().endswith('.csv'):
        input_file = input_file + '.csv'

    if output_file and not output_file.lower().endswith('.csv'):
        output_file = output_file + '.csv'

    # Apply agent defaults if model or temperature not specified
    if model is None or temperature is None:
        defaults = get_agent_default("scoring", provider)
        if model is None:
            model = defaults["model"]
        if temperature is None:
            temperature = defaults["temperature"]

    # Auto-detect conversations JSON if not provided
    if conversations_json_path is None:
        # Derive JSON path from input CSV file name
        # Pattern: {base}_summary.csv -> {base}_conversations.json
        input_base = os.path.splitext(input_file)[0]  # Remove .csv

        # Try multiple patterns in order of likelihood
        candidates = []

        # Pattern 1: "{base}_summary.csv" -> "{base}_conversations.json"
        if input_base.endswith('_summary'):
            candidates.append(f"{input_base[:-8]}_conversations.json")

        # Pattern 2: "{base}_scored.csv" -> "{base}_conversations.json" (re-scoring)
        if input_base.endswith('_scored'):
            candidates.append(f"{input_base[:-7]}_conversations.json")

        # Pattern 3: "{base}.csv" -> "{base}_conversations.json"
        candidates.append(f"{input_base}_conversations.json")

        # Try each candidate
        for candidate in candidates:
            if os.path.exists(candidate):
                conversations_json_path = candidate
                print(f"Auto-detected conversations JSON: {conversations_json_path}")
                break

    # Load conversations from JSON if provided
    conversations_data = None
    if conversations_json_path and os.path.exists(conversations_json_path):
        try:
            with open(conversations_json_path, 'r', encoding='utf-8') as f:
                conversations_data = json.load(f)
            print(f"Loaded conversation histories from {conversations_json_path}")
        except Exception as e:
            print(f"Warning: Could not load conversations JSON: {e}")

    print(f"Starting scoring process with {max_workers} workers using {provider} ({model})...")

    try:
        # Read the input file
        results = pd.read_csv(input_file)

        # Initialize new columns if they don't exist
        if 'Score' not in results.columns:
            results['Score'] = None
        if 'Scoring_Reasoning' not in results.columns:
            results['Scoring_Reasoning'] = None

        # Determine output file path (before early return check)
        actual_output_file = output_file if output_file else input_file.replace('.csv', '_scored.csv')

        # Create a list of unscored rows to process
        rows_to_process = [
            (idx, row) for idx, row in results.iterrows()
            if pd.isna(row['Score'])
        ]

        if not rows_to_process:
            print("All rows already scored!")
            # Save the results to output file before returning
            results.to_csv(actual_output_file, index=False)
            if generate_report:
                _generate_scored_report(results, actual_output_file, conversations_data)
            return results

        # Initialize progress tracker
        total_to_score = len(rows_to_process)
        tracker = BatchProgressTracker(total_to_score)
        print(f"\nStarting scoring of {total_to_score} rows with {max_workers} parallel workers...\n")

        # Set up a lock for DataFrame updates
        df_lock = threading.Lock()
        failed_analyses = []  # Track failed rows for reporting

        # Define a function that includes retry logic and progress tracking
        def process_with_retry(row_data):
            idx, row = row_data
            task_name = _get_task_name(row)
            tracker.start_task(task_name)

            for attempt in range(max_retries + 1):
                try:
                    result = process_single_row(row_data, model=model, provider=provider, conversations_data=conversations_data, temperature=temperature, reasoning=reasoning)
                    tracker.complete_task(task_name)
                    return result
                except Exception as exc:
                    # Don't retry authentication errors
                    if "401" in str(exc) or "API key" in str(exc) or "authentication" in str(exc).lower():
                        tracker.complete_task(task_name)
                        return idx, None, f"API error: {str(exc)}"

                    # For other errors, retry if attempts remain
                    if attempt >= max_retries:
                        tracker.complete_task(task_name)
                        return idx, None, f"Failed after {max_retries + 1} attempts: {str(exc)}"

        # Process rows in parallel
        with ThreadPoolExecutor(max_workers=max_workers) as executor:
            # Submit all jobs
            future_to_row = {
                executor.submit(process_with_retry, row_data): row_data
                for row_data in rows_to_process
            }

            # Process completed jobs
            for future in as_completed(future_to_row):
                row_data = future_to_row[future]
                idx, row = row_data
                task_name = _get_task_name(row)
                try:
                    idx, score, reasoning = future.result()

                    # Safely update DataFrame
                    with df_lock:
                        results.loc[idx, 'Score'] = score
                        results.loc[idx, 'Scoring_Reasoning'] = reasoning

                        # Track failures
                        if score is None:
                            failed_analyses.append((task_name, reasoning))

                        # Save intermediate results
                        results.to_csv(actual_output_file, index=False)
                except Exception as exc:
                    failed_analyses.append((task_name, str(exc)))

        # Finalize progress display
        tracker.finish()

        # Report any failures
        if failed_analyses:
            print(f"\nWarning: {len(failed_analyses)} scoring(s) failed:")
            for task_name, error in failed_analyses:
                print(f"  - {task_name}: {error[:100]}{'...' if len(error) > 100 else ''}")
            print()

        # Check if ALL scoring failed - total failure means no useful output
        if len(failed_analyses) > 0 and len(failed_analyses) == total_to_score:
            error_sample = failed_analyses[0][1][:200] if failed_analyses else "Unknown"
            raise RuntimeError(
                f"\n{'='*60}\n"
                f"SCORING FAILED - All {len(failed_analyses)} clusters failed to score\n"
                f"{'='*60}\n"
                f"Sample error: {error_sample}\n"
                f"{'='*60}"
            )

        # Print summary statistics
        total_rows = len(results)
        scored_rows = results['Score'].notna().sum()
        print(f"Scoring completed. Results saved.")
        print(f"\nSummary:")
        print(f"Total rows: {total_rows}")
        print(f"Successfully scored: {scored_rows}")
        print(f"Failed/Skipped: {total_rows - scored_rows}")

        # Generate HTML report with scores (unless called from pipeline which handles its own)
        if generate_report:
            _generate_scored_report(results, actual_output_file, conversations_data)

        return results

    except Exception as e:
        print(f"Error in runCASSIA_score_batch: {str(e)}")
        raise


def score_annotation_batch(results_file_path, output_file_path=None, max_workers=4, model="anthropic/claude-sonnet-5.6", provider="openrouter"):
    """
    Process and score all rows in a results CSV file in parallel.

    This is a simplified wrapper around runCASSIA_score_batch for backward compatibility.

    Args:
        results_file_path (str): Path to the results CSV file
        output_file_path (str, optional): Path to save the updated results
        max_workers (int): Maximum number of parallel threads
        model (str): Model to use
        provider (str): AI provider to use ('openai', 'anthropic', or 'openrouter')

    Returns:
        pd.DataFrame: Original results with added score and reasoning columns
    """
    return runCASSIA_score_batch(
        input_file=results_file_path,
        output_file=output_file_path,
        max_workers=max_workers,
        model=model,
        provider=provider,
        max_retries=0  # Original behavior had no retry logic
    )
