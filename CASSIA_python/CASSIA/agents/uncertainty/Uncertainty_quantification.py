from concurrent.futures import ThreadPoolExecutor, as_completed
import time
import re
import requests

from CASSIA.core.label_utils import split_labels

# Lazy imports to avoid circular import issues
# runCASSIA and runCASSIA_batch are imported inside functions that need them

def _get_agent_default():
    """Lazy import of get_agent_default to avoid circular imports."""
    try:
        from CASSIA.core.model_settings import get_agent_default
        return get_agent_default
    except ImportError:
        try:
            from ...core.model_settings import get_agent_default
            return get_agent_default
        except ImportError:
            from model_settings import get_agent_default
            return get_agent_default

def _get_runCASSIA():
    """Lazy import of runCASSIA to avoid circular imports."""
    try:
        from CASSIA.engine.tools_function import runCASSIA
        return runCASSIA
    except ImportError:
        try:
            from ...engine.tools_function import runCASSIA
            return runCASSIA
        except ImportError:
            from tools_function import runCASSIA
            return runCASSIA

def _get_runCASSIA_batch():
    """Lazy import of runCASSIA_batch to avoid circular imports."""
    try:
        from CASSIA.engine.tools_function import runCASSIA_batch
        return runCASSIA_batch
    except ImportError:
        try:
            from ...engine.tools_function import runCASSIA_batch
            return runCASSIA_batch
        except ImportError:
            from tools_function import runCASSIA_batch
            return runCASSIA_batch

def _get_call_llm():
    """Lazy import of call_llm to avoid circular imports."""
    try:
        from CASSIA.core.llm_utils import call_llm
        return call_llm
    except ImportError:
        try:
            from ...core.llm_utils import call_llm
            return call_llm
        except ImportError:
            from llm_utils import call_llm
            return call_llm

def _get_get_top_markers():
    """Lazy import of get_top_markers to avoid circular imports."""
    try:
        from CASSIA.core.marker_utils import get_top_markers
        return get_top_markers
    except ImportError:
        try:
            from ...core.marker_utils import get_top_markers
            return get_top_markers
        except ImportError:
            from marker_utils import get_top_markers
            return get_top_markers



def runCASSIA_batch_n_times(n, marker, output_name="cell_type_analysis_results", model=None, temperature=None, tissue="lung", species="human", additional_info=None, celltype_column=None, gene_column_name=None, max_workers=10, batch_max_workers=5, provider="openrouter", max_retries=1, validator_involvement="v1"):
    """
    Run multiple batch cell type analyses in parallel.

    Args:
        n (int): Number of batch analyses to run
        marker: DataFrame or path to CSV file containing marker data
        output_name (str): Base name for output files
        model (str): Model name to use (defaults to provider's uncertainty default)
        temperature (float): Temperature parameter for the model
        tissue (str): Tissue type
        species (str): Species type
        additional_info (str): Additional information for analysis
        celltype_column (str): Name of column containing cell types
        gene_column_name (str): Name of column containing gene lists
        max_workers (int): Maximum number of workers for each batch
        batch_max_workers (int): Maximum number of concurrent batch runs
        provider (str): AI provider to use ('openai', 'anthropic', 'openrouter', or a custom URL)
        max_retries (int): Maximum number of retries for failed analyses
        validator_involvement (str): Validator involvement level ('v0' for high involvement, 'v1' for moderate involvement)

    Returns:
        None: Results are saved to files
    """
    import threading as _threading

    # Apply agent defaults if model or temperature not specified
    if model is None or temperature is None:
        get_agent_default = _get_agent_default()
        defaults = get_agent_default("uncertainty", provider)
        if model is None:
            model = defaults["model"]
        if temperature is None:
            temperature = defaults["temperature"]
    # Import and call validation function (fail-fast)
    try:
        from CASSIA.core.validation import validate_runCASSIA_uncertainty_inputs
    except ImportError:
        try:
            from ...core.validation import validate_runCASSIA_uncertainty_inputs
        except ImportError:
            # Skip validation if import fails (legacy fallback)
            validate_runCASSIA_uncertainty_inputs = None

    if validate_runCASSIA_uncertainty_inputs is not None:
        validate_runCASSIA_uncertainty_inputs(n=n)

    # Thread-safe progress tracking for top-level overview
    _progress_lock = _threading.Lock()
    _completed_batches = [0]  # Use list to allow modification in nested function
    _active_batches = set()

    def _print_progress():
        """Print a clean progress summary."""
        with _progress_lock:
            active_str = ", ".join(sorted(_active_batches)) if _active_batches else "None"
            pct = (_completed_batches[0] / n) * 100
            bar_width = 30
            filled = int(bar_width * _completed_batches[0] / n)
            bar = '█' * filled + '░' * (bar_width - filled)
            print(f"\r[UQ Progress] [{bar}] {_completed_batches[0]}/{n} batches ({pct:.0f}%) | Active: {active_str}    ", end="", flush=True)

    def single_batch_run(i):
        output_json_name = f"{output_name}_{i+1}.json"
        batch_label = f"Batch {i+1}"

        # Mark as active
        with _progress_lock:
            _active_batches.add(batch_label)
        _print_progress()

        start_time = time.time()
        runCASSIA_batch = _get_runCASSIA_batch()
        result = runCASSIA_batch(
            marker=marker,
            output_name=output_json_name,
            model=model,
            temperature=temperature,
            tissue=tissue,
            species=species,
            additional_info=additional_info,
            celltype_column=celltype_column,
            gene_column_name=gene_column_name,
            max_workers=max_workers,
            provider=provider,
            max_retries=max_retries,
            validator_involvement=validator_involvement,
            verbose=False  # Disable individual progress bars to prevent terminal flashing
        )
        end_time = time.time()

        # Mark as complete
        with _progress_lock:
            _active_batches.discard(batch_label)
            _completed_batches[0] += 1
        _print_progress()

        return i, result, output_json_name, end_time - start_time

    all_results = []
    start_time = time.time()

    print(f"\n=== Uncertainty Quantification: Running {n} batch analyses ===")
    print(f"Model: {model} | Provider: {provider} | Workers per batch: {max_workers}")
    print()

    with ThreadPoolExecutor(max_workers=batch_max_workers) as executor:
        future_to_index = {executor.submit(single_batch_run, i): i for i in range(n)}

        for future in as_completed(future_to_index):
            index = future_to_index[future]
            try:
                index, result, output_json_name, duration = future.result()
                all_results.append((index, result, output_json_name))
                print(f"\n✓ Batch {index+1} completed in {duration:.1f}s → {output_json_name}")
            except Exception as exc:
                print(f'\n✗ Batch {index+1} failed: {exc}')

    end_time = time.time()
    print(f"\n{'='*50}")
    print(f"✓ All {n} batch runs completed in {end_time - start_time:.1f} seconds")

    return None

    #return all_results



def run_single_analysis(args):
    index, tissue, species, additional_info, temperature, marker_list, model, provider, validator_involvement, use_reference, reasoning = args
    print(f"Starting analysis {index+1}")
    start_time = time.time()
    try:
        runCASSIA = _get_runCASSIA()
        result = runCASSIA(
            tissue=tissue,
            species=species,
            additional_info=additional_info,
            temperature=temperature,
            marker_list=marker_list,
            model=model,
            provider=provider,
            validator_involvement=validator_involvement,
            use_reference=use_reference,
            reasoning=reasoning
        )
        end_time = time.time()
        print(f"Finished analysis {index+1} in {end_time - start_time:.2f} seconds")
        return index, result
    except Exception as e:
        print(f"Error in analysis {index+1}: {str(e)}")
        return index, None





def runCASSIA_n_times(n, tissue, species, additional_info, temperature, marker_list, model, max_workers=10, provider="openrouter", validator_involvement="v1", use_reference=False, reasoning=None):
    """
    Run multiple cell type analyses in parallel.

    Args:
        n (int): Number of analyses to run
        tissue (str): Tissue type
        species (str): Species type
        additional_info (str): Additional information for analysis
        temperature (float): Temperature parameter for the model
        marker_list (list): List of markers to analyze
        model (str): Model name to use
        max_workers (int): Maximum number of parallel workers
        provider (str): AI provider to use ('openai', 'anthropic', 'openrouter', or a custom URL)
        validator_involvement (str): Validator involvement level
        use_reference (bool): Whether to use reference-based annotation for complex cases
        reasoning (str, optional): Reasoning effort level ("low", "medium", "high")

    Returns:
        dict: Dictionary of analysis results indexed by iteration number (each result is a 3-tuple)
    """
    # Import and call validation function (fail-fast)
    try:
        from CASSIA.core.validation import validate_runCASSIA_uncertainty_inputs
    except ImportError:
        try:
            from ...core.validation import validate_runCASSIA_uncertainty_inputs
        except ImportError:
            # Skip validation if import fails (legacy fallback)
            validate_runCASSIA_uncertainty_inputs = None

    if validate_runCASSIA_uncertainty_inputs is not None:
        validate_runCASSIA_uncertainty_inputs(n=n, marker_list=marker_list)

    print(f"Starting {n} parallel analyses")
    start_time = time.time()

    results = {}

    with ThreadPoolExecutor(max_workers=max_workers) as executor:
        # Submit all tasks with the provider parameter
        future_to_index = {
            executor.submit(
                run_single_analysis,
                (i, tissue, species, additional_info, temperature, marker_list, model, provider, validator_involvement, use_reference, reasoning)
            ): i for i in range(n)
        }
        
        for future in as_completed(future_to_index):
            index = future_to_index[future]
            try:
                index, result = future.result()
                if result:
                    results[index] = result
            except Exception as exc:
                print(f'Analysis {index+1} generated an exception: {exc}')
    
    end_time = time.time()
    print(f"All analyses completed in {end_time - start_time:.2f} seconds")
    return results







def parse_results_to_dict(result_string):
    """
    Robust parsing function that tries multiple regex patterns to handle different model outputs.
    """
    
    # Define multiple patterns to try, in order of preference
    patterns = [
        # Original strict pattern: result1:(cell_type, subtype) or result1:[cell_type, subtype]
        r"result(\d+):[\(\[]([^\]\)]+)[\)\]]",
        
        # Case insensitive with optional spaces: Result 1: (cell_type, subtype)
        r"(?i)result\s*(\d+)\s*:\s*[\(\[]([^\]\)]+)[\)\]]",
        
        # Simple numbered format: 1. (cell_type, subtype) or 1: (cell_type, subtype)
        r"(\d+)[\.\:]\s*[\(\[]([^\]\)]+)[\)\]]",
        
        # Even more flexible: any number followed by parentheses/brackets
        r"(\d+)[^\(\[]*[\(\[]([^\]\)]+)[\)\]]",
        
        # Pattern for results without explicit numbering but with parentheses
        r"[\(\[]([^,\]\)]+),\s*([^\]\)]+)[\)\]]",
        
        # Very loose pattern: find any content in parentheses with comma
        r"[\(\[]([^,\]\)]{3,}),\s*([^\]\)]{2,})[\)\]]"
    ]
    
    parsed_results = {}
    
    # Try each pattern until we find matches
    for pattern_idx, pattern in enumerate(patterns):
        matches = re.findall(pattern, result_string, re.IGNORECASE)
        
        if matches:
            print(f"Successfully parsed using pattern {pattern_idx + 1}: {pattern}")
            break
    
    # If no numbered patterns worked, try the non-numbered ones differently
    if not matches and pattern_idx >= 4:  # If we reached the non-numbered patterns
        # For non-numbered patterns, create sequential numbering
        sequential_matches = re.findall(patterns[4], result_string, re.IGNORECASE)
        if sequential_matches:
            matches = [(str(i+1), cell_types) for i, cell_types in enumerate(sequential_matches)]
            print(f"Created sequential numbering from pattern matches")
        else:
            sequential_matches = re.findall(patterns[5], result_string, re.IGNORECASE)
            if sequential_matches:
                matches = [(str(i+1), cell_types) for i, cell_types in enumerate(sequential_matches)]
                print(f"Created sequential numbering from loose pattern matches")
    
    # Parse each result
    for match in matches:
        try:
            if len(match) == 2:
                result_num, cell_types = match
            else:
                # Handle case where match might have different structure
                result_num = str(len(parsed_results) + 1)
                cell_types = str(match)
            
            # Handle different cell type formats
            if isinstance(cell_types, tuple):
                # If cell_types is already a tuple (from non-numbered patterns)
                cell_type_list = [str(ct).strip().strip("'\"") for ct in cell_types]
            else:
                # Split cell types, handling potential commas within cell type names
                # Try different splitting approaches
                if ',' in cell_types:
                    # Split by comma and clean up
                    cell_type_list = [ct.strip().strip("'\"") for ct in cell_types.split(',')]
                else:
                    # If no comma, try to split by other delimiters
                    for delimiter in [';', '|', ' and ', ' & ']:
                        if delimiter in cell_types:
                            cell_type_list = [ct.strip().strip("'\"") for ct in cell_types.split(delimiter)]
                            break
                    else:
                        # If no delimiter found, treat as single cell type
                        cell_type_list = [cell_types.strip().strip("'\"")]
            
            # Clean up cell types - remove common prefixes/suffixes that models might add
            cleaned_cell_types = []
            for ct in cell_type_list:
                ct = ct.strip()
                # Remove common model artifacts
                ct = re.sub(r'^(cell type:?\s*|type:?\s*)', '', ct, flags=re.IGNORECASE)
                ct = re.sub(r'\s*(cell type|type)\s*$', '', ct, flags=re.IGNORECASE)
                if ct:  # Only add non-empty cell types
                    cleaned_cell_types.append(ct)
            
            # Ensure we have at least two cell types (main and sub)
            while len(cleaned_cell_types) < 2:
                cleaned_cell_types.append("N/A")
            
            parsed_results[f"result{result_num}"] = tuple(cleaned_cell_types[:2])
            
        except Exception as e:
            print(f"Error parsing match {match}: {str(e)}")
            continue
    
    # If still no results, try one last desperate attempt
    if not parsed_results:
        print("No patterns matched. Attempting fallback parsing...")
        # Look for any two consecutive words that might be cell types
        fallback_pattern = r'\b([A-Z][a-z]+(?:\s+[A-Z][a-z]+)*)\s*,?\s*([A-Z][a-z]+(?:\s+[A-Z][a-z]+)*)\b'
        fallback_matches = re.findall(fallback_pattern, result_string)
        
        for i, (general, specific) in enumerate(fallback_matches[:5]):  # Limit to first 5 matches
            if general.lower() != specific.lower():  # Avoid duplicates
                parsed_results[f"result{i+1}"] = (general, specific)
        
        if parsed_results:
            print(f"Fallback parsing found {len(parsed_results)} potential cell type pairs")
    
    if not parsed_results:
        print("Warning: No results found to parse from input:")
        print(f"Input string: {result_string[:200]}..." if len(result_string) > 200 else result_string)
    
    return parsed_results



def extract_celltypes_from_llm(llm_response, provider="openai", single_analysis=False):
    """
    Unified function to extract cell type information from LLM responses.
    Handles differences in response format between different providers.
    
    Args:
        llm_response: The text response from the LLM
        provider: The provider that generated the response ("openai", "anthropic", "openrouter", or a custom URL)
        single_analysis: Whether this is from a single analysis (different return format)
        
    Returns:
        If single_analysis=False:
            general_celltype, sub_celltype, mixed_celltypes, consensus_score
        If single_analysis=True:
            general_celltype, sub_celltype, mixed_celltypes
    """
    import json
    import re
    
    # Default return values
    default_not_found = "Not found"
    default_score = 0
    
    # Try multiple extraction methods for all providers
    json_match = None
    
    # First try to extract JSON from <json> tags (common for Claude and some custom APIs)
    if not json_match:
        json_match = re.search(r'<json>(.*?)</json>', llm_response, re.DOTALL)
        
    # Try json> format (sometimes Claude drops the opening <)
        if not json_match:
            json_match = re.search(r'json>(.*?)</json>', llm_response, re.DOTALL)
    
    # Try markdown code blocks (common for OpenAI and some custom APIs)
    if not json_match:
        json_match = re.search(r'```json\n(.*?)\n```', llm_response, re.DOTALL)
        
    # Try code blocks with different formatting
    if not json_match:
        json_match = re.search(r'```\s*json\s*(.*?)\s*```', llm_response, re.DOTALL)
    
    # If still no match, try to find JSON object directly
    if not json_match:
        json_match = re.search(r'\{[\s\S]*\}', llm_response)
    
    # Process the match if found
    if json_match:
        try:
            # Extract captured JSON body when the matched regex has a capture group;
            # otherwise fall back to the full matched JSON object (avoids IndexError
            # when non-JSON code fences or unclosed <json> tags appear in prose).
            json_str = json_match.group(1) if json_match.lastindex else json_match.group(0)
            json_str = json_str.strip()
                
            # Parse the JSON
            data = json.loads(json_str)
            
            final_results = data.get("final_results", [])
            mixed_celltypes = data.get("possible_mixed_celltypes", [])
            consensus_score = data.get("consensus_score", default_score)
            
            general_celltype = final_results[0] if len(final_results) > 0 else default_not_found
            sub_celltype = final_results[1] if len(final_results) > 1 else default_not_found
            
            # For single analysis, if general_celltype indicates no consensus, use mixed_celltypes
            if single_analysis and general_celltype.lower().startswith("no consensus"):
                general_celltype = ", ".join(mixed_celltypes)
            
            if single_analysis:
                return general_celltype, sub_celltype, mixed_celltypes
            else:
                return general_celltype, sub_celltype, mixed_celltypes, consensus_score
        except json.JSONDecodeError:
            print("Error decoding JSON from LLM response")
            print(f"Attempted to parse: {json_str if 'json_str' in locals() else 'No JSON found'}")
    else:
        print("No JSON data found in the LLM response")
        print(f"Full response: {llm_response[:500]}...")  # Print first 500 chars to avoid overwhelming output
    
    if single_analysis:
        return default_not_found, default_not_found, []
    else:
        return default_not_found, default_not_found, [], default_score


def consensus_similarity_flexible(results, main_weight=0.7, sub_weight=0.3):
    """
    Calculate consensus similarity from runCASSIA_n_times results.

    Args:
        results: dict where values are 3-tuples (analysis_result, conversation_history, reference_info)
                 analysis_result is a dict with 'main_cell_type' and 'sub_cell_types' keys
        main_weight: weight for main cell type agreement
        sub_weight: weight for sub cell type agreement

    Returns:
        tuple: (similarity_score, consensus_general, consensus_sub)
    """
    # Check if results is empty
    if not results:
        print("Warning: No results to calculate consensus similarity")
        return 0.0, "Unknown", "Unknown"

    # Extract cell types from the 3-tuple structure
    # result[0] is the analysis_result dict, result[1] is conversation_history, result[2] is reference_info
    general_types = [result[0]['main_cell_type'] for result in results.values() if result[0] and 'main_cell_type' in result[0]]
    sub_types = [', '.join(result[0].get('sub_cell_types', [])) for result in results.values() if result[0]]

    # Check if general_types or sub_types is empty
    if not general_types or not sub_types:
        print("Warning: Empty general_types or sub_types in consensus calculation")
        return 0.0, "Unknown", "Unknown"

    # Use Counter to get most common types
    from collections import Counter
    general_counter = Counter(general_types)
    sub_counter = Counter(sub_types)

    # Check if Counter is empty
    if not general_counter or not sub_counter:
        print("Warning: Empty counter in consensus calculation")
        return 0.0, "Unknown", "Unknown"

    consensus_general = general_counter.most_common(1)[0][0]
    consensus_sub = sub_counter.most_common(1)[0][0]

    total_score = 0
    for result in results.values():
        if not result[0]:
            continue
        result_general = result[0].get('main_cell_type', '')
        result_sub = ', '.join(result[0].get('sub_cell_types', []))

        if result_general == consensus_general:
            total_score += main_weight
        elif result_general == consensus_sub:
            total_score += main_weight * sub_weight

        if result_sub == consensus_sub:
            total_score += sub_weight
        elif result_sub == consensus_general:
            total_score += sub_weight * main_weight

    similarity_score = total_score / (len(results) * (main_weight + sub_weight))

    return similarity_score, consensus_general, consensus_sub


def consensus_similarity_from_tuples(parsed_results, main_weight=0.7, sub_weight=0.3):
    """
    Calculate consensus similarity from parsed results with simple tuple format.

    Args:
        parsed_results: dict where values are tuples (main_type, sub_type)
                       e.g., {"result1": ("Plasma Cell", "IgA-producing"), ...}
        main_weight: weight for main cell type agreement
        sub_weight: weight for sub cell type agreement

    Returns:
        tuple: (similarity_score, consensus_general, consensus_sub)
    """
    from collections import Counter

    if not parsed_results:
        return 0.0, "Unknown", "Unknown"

    # Extract cell types from the tuple structure
    general_types = []
    sub_types = []

    for key, value in parsed_results.items():
        if isinstance(value, tuple) and len(value) >= 2:
            main_type = str(value[0]).strip() if value[0] else "Unknown"
            sub_type = str(value[1]).strip() if value[1] else "Unknown"
            general_types.append(main_type)
            sub_types.append(sub_type)

    if not general_types or not sub_types:
        return 0.0, "Unknown", "Unknown"

    # Get consensus (most common) types
    general_counter = Counter(general_types)
    sub_counter = Counter(sub_types)

    consensus_general = general_counter.most_common(1)[0][0]
    consensus_sub = sub_counter.most_common(1)[0][0]

    # Calculate similarity score based on agreement with consensus
    total_score = 0
    for key, value in parsed_results.items():
        if isinstance(value, tuple) and len(value) >= 2:
            result_general = str(value[0]).strip() if value[0] else ""
            result_sub = str(value[1]).strip() if value[1] else ""

            if result_general == consensus_general:
                total_score += main_weight

            if result_sub == consensus_sub:
                total_score += sub_weight

    similarity_score = total_score / (len(parsed_results) * (main_weight + sub_weight))

    return similarity_score, consensus_general, consensus_sub




def agent_unification(prompt, system_prompt='''You are a careful professional biologist, specializing in single-cell RNA-seq analysis. You will be given a series of results from a celltype annotator. 

Your task is to unify all the celltype names, so that same celltype have the same name. Follow these rules EXACTLY:

1. The first letter of each word should be CAPITAL and others should be lowercase
2. Remove plurals (e.g., "cells" becomes "cell")  
3. Unify similar terms: "stem", "progenitor", and "immature" mean the same thing
4. Keep the exact same format as the input - only change the cell type names
5. ALWAYS wrap your output in <results></results> tags

CRITICAL: You MUST preserve the exact input format. If input is "result1:(cell1, cell2)" then output MUST be "result1:(Cell1, Cell2)"

Examples:

Input format:      
result1:(immune cell, t cell),result2:(Immune cells,t cell),result3:(T cell, cd8+ t cell)
                  
Output format:
<results>result1:(Immune Cell, T Cell),result2:(Immune Cell, T Cell),result3:(T Cell, Cd8+ T Cell)</results>

Another example:
                      
Input format:      
result1:(Hematopoietic stem/progenitor cells (HSPCs), T cell progenitors),result2:(Hematopoietic Progenitor cells,t cell),result3:(Hematopoietic progenitor cells, T cell)
                  
Output format:
<results>result1:(Hematopoietic Progenitor Cell, T Cell Progenitor),result2:(Hematopoietic Progenitor Cell, T Cell),result3:(Hematopoietic Progenitor Cell, T Cell)</results>

REMEMBER: Always use <results></results> tags around your output and maintain the exact same structure as the input.
''', model=None, provider="openai", temperature=0, deplural_only=False):
    """
    Unified function to call any LLM provider for cell type name unification.
    
    Args:
        prompt: The unification prompt containing cell type names to unify
        system_prompt: Instructions for the LLM
        model: Model to use (defaults to provider's default if None)
        provider: LLM provider ("openai", "anthropic", "openrouter", or a custom URL)
        temperature: Temperature for generation (0-1)
        deplural_only: If True, only removes plurals without other unification
    
    Returns:
        The unified cell type names as a string
    """
    # If deplural_only is True, override the system prompt
    if deplural_only:
        system_prompt = "Remove the plural for celltype name, keep the original input format."
    
    # Select default model based on provider if not specified
    if model is None:
        try:
            from ...core.model_settings import get_agent_default
            defaults = get_agent_default("uncertainty", provider)
            model = defaults["model"]
        except Exception:
            model = "deepseek-flash" if provider.startswith("http") else None
    
    # Call LLM using the unified function
    call_llm = _get_call_llm()
    result = call_llm(
        prompt=prompt,
        provider=provider,
        model=model,
        temperature=temperature,
        system_prompt=system_prompt,
        max_tokens=4096  # Set to maximum allowed for most models
    )

    # Process the result for all providers to extract content from <results> tags
    # This ensures consistent behavior regardless of provider
    if not deplural_only:
        import re
        results_match = re.search(r'<results>(.*?)</results>', result, re.DOTALL)
        if results_match:
            return results_match.group(1)
    
    return result







def agent_judgement(prompt, system_prompt='''You are a careful professional biologist, specializing in single-cell RNA-seq analysis. You will be given a series of results from a cell type annotator.
Your task is to determine the consensus cell type. The first entry of each result is the general cell type and the second entry is the subtype. You should provide the final general cell type and the subtype. Considering all results, if you think there is very strong evidence of mixed cell types, please also list them. Please give your step-by-step reasoning and the final answer. We also want to know how robust our reuslts are, please give a consensus score ranging from 0 to 100 to show how similar the results are from different runs. $10,000 will be rewarded for the correct answer.
Output in JSON format:
{
"final_results": [
"General cell type here",
"Sub cell type here"
],
"possible_mixed_celltypes": [
"Mixed cell type 1 here",
"Mixed cell type 2 here"
],
"consensus_score": 0-100
}

'''
    , model=None, provider="openai", temperature=0, single_analysis=False, use_json_tags=False):
    """
    Unified function to call any LLM provider for cell type judgment.
    
    Args:
        prompt: The prompt containing cell type info for judgment
        system_prompt: Instructions for the LLM
        model: Model to use (defaults to provider's default if None)
        provider: LLM provider ("openai", "anthropic", "openrouter", or a custom URL)
        temperature: Temperature for generation (0-1)
        single_analysis: Whether this is a single analysis judgment 
        use_json_tags: Whether to add <json></json> tags around the output
        
    Returns:
        The judgment result as a string
    """
    # Select default model based on provider if not specified
    if model is None:
        try:
            from ...core.model_settings import get_agent_default
            defaults = get_agent_default("uncertainty", provider)
            model = defaults["model"]
        except Exception:
            model = "deepseek-flash" if provider.startswith("http") else None
            
    # Modify system prompt for all providers to include JSON tags
    # This helps standardize the output format across all providers
    if use_json_tags:
        # Replace the JSON format instruction to include tags
        if "Output in JSON format:" in system_prompt:
            system_prompt = system_prompt.replace(
                "Output in JSON format:", 
                "Output in JSON format with tags:"
            ).replace(
                "consensus_score\": 0-100\n}", 
                "consensus_score\": 0-100\n}</json>"
            ).replace(
                "{\n", 
                "<json>{\n"
            )
    
    # Call LLM using the unified function
    call_llm = _get_call_llm()
    return call_llm(
        prompt=prompt,
        provider=provider,
        model=model,
        temperature=temperature,
        system_prompt=system_prompt
    )





def agent_unification_deplural(prompt, model=None, provider="openrouter", temperature=None):
    """
    Wrapper around agent_unification that only removes plurals from cell type names.

    Args:
        prompt: The prompt containing cell type names to depluralize
        model: Model to use (defaults to provider's uncertainty default)
        provider: LLM provider ("openai", "anthropic", "openrouter", or a custom URL)
        temperature: Temperature for generation (0-1)

    Returns:
        The depluralized cell type names as a string
    """
    # Apply agent defaults if model or temperature not specified
    if model is None or temperature is None:
        get_agent_default = _get_agent_default()
        defaults = get_agent_default("uncertainty", provider)
        if model is None:
            model = defaults["model"]
        if temperature is None:
            temperature = defaults["temperature"]

    return agent_unification(
        prompt=prompt,
        model=model,
        provider=provider,
        temperature=temperature,
        deplural_only=True
    )



def _lookup_cell_ontology(cell_type_name, ontology="CL"):
    """Find the ontology term whose label or synonym is exactly *cell_type_name*.

    A fuzzy search returns the nearest term, which can be a different cell type
    ("NK cell" became "mature NK T cell"), so anything but an exact match
    (ignoring case) is dropped and the caller keeps the original name.

    Returns:
        tuple: (obo_id, label), or (None, None) without an exact match
    """
    name = " ".join(str(cell_type_name).split()).lower()
    if not name:
        return None, None
    params = {
        "q": cell_type_name,
        "ontology": ontology,
        "rows": 10,
        "exact": "true",
        "fieldList": "obo_id,label,synonym",
    }
    try:
        response = requests.get("https://www.ebi.ac.uk/ols4/api/search", params=params, timeout=20)
        response.raise_for_status()
        docs = response.json().get("response", {}).get("docs", [])
    except (requests.RequestException, ValueError):
        return None, None

    for doc in docs:
        if (doc.get("label") or "").lower() == name:
            return doc.get("obo_id"), doc["label"]
    for doc in docs:
        if doc.get("label") and name in [str(x).lower() for x in doc.get("synonym") or []]:
            return doc.get("obo_id"), doc["label"]
    return None, None


def get_cell_type_info(cell_type_name, ontology="CL"):
    # Check if the cell type name contains "mixed" (case-insensitive)
    if "mixed" in cell_type_name.lower():
        return "mixed cell population", "mixed cell population"
    return _lookup_cell_ontology(cell_type_name, ontology)


def standardize_cell_types(input_string):
    """
    Robust standardization function that tries multiple parsing approaches.
    If parsing fails, it returns the original input_string.
    """
    # Remove all hyphens from the input string
    current_input_string = input_string.replace("-", " ")
    
    results = []
    parsing_successful = False

    # Try multiple regex patterns to extract results
    patterns = [
        # Original strict pattern with single quotes
        r"result\d+:\('([^']+)', '([^']+)'\)",
        # Pattern with double quotes
        r"result\d+:\(\"([^\"]+)\", \"([^\"]+)\"\)",
        # Pattern without quotes
        r"result\d+:\(([^,]+), ([^)]+)\)",
        # Case insensitive result pattern
        r"(?i)result\s*\d+\s*:\s*[\(\[]([^,\]\)]+),\s*([^\]\)]+)[\)\]]",
        # Very flexible pattern
        r"(?i)\d+[^\(\[]*[\(\[]([^,\]\)]+),\s*([^\]\)]+)[\)\]]"
    ]
    
    # Try each pattern until we find matches
    for pattern_idx, pattern in enumerate(patterns):
        results = re.findall(pattern, current_input_string)
        if results:
            print(f"Standardization: Successfully parsed using pattern {pattern_idx + 1}")
            parsing_successful = True
            break
    
    # If no pattern worked, try to use the robust parser
    if not parsing_successful:
        print(f"Standardization: No direct patterns matched, trying robust parser...")
        parsed_dict = parse_results_to_dict(current_input_string)
        
        if parsed_dict:
            # Convert parsed dictionary back to tuples
            results = [(cell_types[0], cell_types[1]) for cell_types in parsed_dict.values()]
            print(f"Standardization: Extracted {len(results)} results using robust parser")
            parsing_successful = True

    # If parsing failed after all attempts
    if not parsing_successful: # or not results
        print("Warning: No results found to standardize.")
        print(f"Input string for standardization was: {input_string[:200]}..." if len(input_string) > 200 else input_string)
        return input_string # Return the original input_string if parsing failed
    
    standardized_results_list = []
    for i, (general_type, specific_type) in enumerate(results, 1):
        # Clean up the cell types before ontology lookup
        general_type = general_type.strip().strip("'\"")
        specific_type = specific_type.strip().strip("'\"")
        
        # Search for standardized names
        _, general_label = get_cell_type_info(general_type)
        _, specific_label = get_cell_type_info(specific_type)
        
        # Use original names if no standardized names found
        general_label = general_label or general_type
        specific_label = specific_label or specific_type
        
        standardized_results_list.append(f"result{i}:('{general_label}', '{specific_label}')")
    
    return ",".join(standardized_results_list)


import pandas as pd
import glob
from collections import defaultdict


def organize_batch_results(marker, file_pattern, celltype_column=None):
    # Read marker data
    if isinstance(marker, pd.DataFrame):
        df = marker.copy()
    elif isinstance(marker, str):
        df = pd.read_csv(marker)
    else:
        raise ValueError("marker must be either a pandas DataFrame or a string path to a CSV file")

    # Drop any unnamed index columns that pandas creates when loading CSVs with row indices
    unnamed_cols = [col for col in df.columns if col.startswith('Unnamed:')]
    if unnamed_cols:
        df = df.drop(columns=unnamed_cols)

    # Detect if this is pre-processed marker data (cell type + comma-separated markers)
    def _is_preformatted_markers(df):
        """Check if dataframe is already in pre-processed format."""
        # Simple check: 2 columns = pre-processed
        if len(df.columns) == 2:
            return True
        # Check if any column contains comma-separated marker lists
        for col in df.columns:
            sample = df[col].dropna().head(3)
            if len(sample) > 0:
                has_commas = sample.astype(str).str.contains(',').any()
                if has_commas:
                    first_val = str(sample.iloc[0])
                    if ',' in first_val and len(first_val.split(',')) > 3:
                        return True
        return False

    # Only process with get_top_markers if not already pre-processed
    if _is_preformatted_markers(df):
        marker = df  # Use the DataFrame directly
    else:
        get_top_markers = _get_get_top_markers()
        marker = get_top_markers(df, n_genes=50)
        
    # If celltype_column is not provided, use the first column
    if celltype_column is None:
        celltype_column = marker.columns[0]
    
    marker_celltype = marker[celltype_column]

    # Use glob to find all matching files
    file_list = sorted(glob.glob(file_pattern))

    # Initialize a defaultdict to store results for each cell type
    results = defaultdict(list)

    # Loop through each file (round of results)
    for file in file_list:
        df = pd.read_csv(file)

        # Determine the cluster column name (new name first, then fall back to old name)
        if 'Cluster ID' in df.columns:
            cluster_col = 'Cluster ID'
        elif 'Result ID' in df.columns:
            cluster_col = 'Result ID'
        else:
            cluster_col = 'True Cell Type'
        df[cluster_col] = df[cluster_col].astype(str)

        # Try name-based matching first, track which clusters matched
        matched_celltypes = set()
        for celltype in marker_celltype:
            row = df[df[cluster_col] == str(celltype)]
            if not row.empty:
                matched_celltypes.add(celltype)
                predicted_general = row.iloc[0, 1]
                predicted_subtypes = row.iloc[0, 2]
                first_subtype = split_labels(predicted_subtypes)[0] if pd.notna(predicted_subtypes) else 'N/A'
                results[celltype].append((predicted_general, first_subtype))

        # For any unmatched clusters, fall back to positional matching
        # This handles subclustering CSVs where the LLM returns different cluster IDs
        # (e.g., numeric "0","1","2" instead of "monocyte","plasma cell",
        #  or truncated names like "plasma" instead of "plasma cell")
        unmatched = [ct for ct in marker_celltype if ct not in matched_celltypes]
        if unmatched and len(df) > 0:
            for i, celltype in enumerate(marker_celltype):
                if celltype not in matched_celltypes and i < len(df):
                    predicted_general = df.iloc[i, 1]
                    predicted_subtypes = df.iloc[i, 2]
                    first_subtype = split_labels(predicted_subtypes)[0] if pd.notna(predicted_subtypes) else 'N/A'
                    results[celltype].append((predicted_general, first_subtype))

    # Convert the defaultdict to a regular dict for easier handling
    organized_results = dict(results)
    
    return organized_results


def _llm_call_with_retry(func, max_retries=2, **kwargs):
    """Call an LLM function with retry on timeout/network errors."""
    last_error = None
    for attempt in range(1 + max_retries):
        try:
            return func(**kwargs)
        except Exception as e:
            last_error = e
            error_str = str(e).lower()
            is_retryable = any(kw in error_str for kw in ['timeout', 'timed out', 'connection', 'read timed out'])
            if is_retryable and attempt < max_retries:
                print(f"  Retry {attempt + 1}/{max_retries} after error: {str(e)[:100]}")
                continue
            raise last_error


def process_cell_type_variance_analysis_batch(results, model=None, provider="openai", temperature=0.0, main_weight=0.5, sub_weight=0.5, include_ontology=True):
    """
    Unified function to process cell type variance analysis for batch results.
    
    Args:
        results: The formatted batch results string
        model: Model to use (defaults to provider's default if None)
        provider: LLM provider ("openai", "anthropic", "openrouter", or a custom URL)
        temperature: Temperature for generation (0-1)
        main_weight: Weight for the main cell type in similarity calculation
        sub_weight: Weight for the sub cell type in similarity calculation
        include_ontology: Whether to include ontology-based standardization (additional analysis)
        
    Returns:
        Dictionary containing processed results
    """
    
    # Default model based on provider if not specified
    if model is None:
        try:
            from ...core.model_settings import get_agent_default
            defaults = get_agent_default("uncertainty", provider)
            model = defaults["model"]
        except Exception:
            model = "deepseek-flash" if provider.startswith("http") else None
    
    # Extract and format results using the unified agent_unification function
    try:
        results_unification_llm = _llm_call_with_retry(
            agent_unification,
            prompt=results,
            model=model,
            provider=provider,
            temperature=temperature
        )
    except Exception as e:
        print(f"Error in agent_unification: {str(e)}")
        results_unification_llm = results  # Fall back to original results
    
    # Process with ontology if requested
    ontology_results_available = False
    if include_ontology:
        try:
            # Depluralize using unified function
            results_depluar = _llm_call_with_retry(
                agent_unification_deplural,
                prompt=results, # This 'results' is the original full batch string
                model=model,
                provider=provider,
                temperature=temperature
            )
            
            # Attempt to standardize cell types
            result_unified_oncology = standardize_cell_types(results_depluar)
            results_depluar_retry = None # Initialize results_depluar_retry to None
            
            # Check if standardization failed (returned input string unchanged)
            # and if the input string was non-trivial
            if result_unified_oncology == results_depluar and results_depluar and results_depluar.strip():
                print("Standardization failed on first attempt. Attempting re-generation of depluralized string and retrying standardization...")
                # Re-run depluralization
                results_depluar_retry = _llm_call_with_retry(
                    agent_unification_deplural,
                    prompt=results, # Use the same original prompt
                    model=model,
                    provider=provider,
                    temperature=temperature
                )
                # Retry standardization with the new depluralized string
                result_unified_oncology = standardize_cell_types(results_depluar_retry)
                # If it still fails, result_unified_oncology will be results_depluar_retry. 
                # The subsequent logic will handle it as a failed standardization.

            # Check if any actual standardization occurred or if it's still the raw depluralized string
            if result_unified_oncology != results_depluar and \
               (results_depluar_retry is None or result_unified_oncology != results_depluar_retry):
                 ontology_results_available = True
            else:
                 # This means even after a potential retry, standardization didn't change the string,
                 # or the initial standardization worked but produced the same string (e.g., already standardized)
                 # or it failed and returned the input string.
                 # We should consider it not truly "available" if it's identical to the unstandardized depluralized form
                 # unless results_depluar itself was already in the final standardized format.
                 # A simple check is if it contains "result1:(" which is our target format.
                 if "result1:(" in result_unified_oncology:
                     ontology_results_available = True
                 else:
                     ontology_results_available = False
                     print("Ontology standardization did not produce a parseable result or made no changes.")

        except Exception as e:
            print(f"Error in ontology processing: {str(e)}")
            result_unified_oncology = results  # Fall back to original results
    
    # Consensus judgment using unified function - always use JSON tags for consistency
    try:
        result_consensus_from_llm = _llm_call_with_retry(
            agent_judgement,
            prompt=results_unification_llm,
            model=model,
            provider=provider,
            temperature=temperature,
            use_json_tags=True  # Always use JSON tags for all providers
        )
    except Exception as e:
        print(f"Error in agent_judgement: {str(e)}")
        result_consensus_from_llm = "{}"  # Empty JSON as fallback
    
    # Extract consensus celltypes using unified function
    try:
        general_celltype, sub_celltype, mixed_types, llm_generated_consensus_score_llm = extract_celltypes_from_llm(
            llm_response=result_consensus_from_llm,
            provider=provider
        )
    except Exception as e:
        print(f"Error extracting celltypes: {str(e)}")
        general_celltype, sub_celltype, mixed_types, llm_generated_consensus_score_llm = "Unknown", "Unknown", [], 0
    
    # Calculate similarity score
    try:
        parsed_results_llm = parse_results_to_dict(results_unification_llm)
        consensus_score_llm, consensus_1_llm, consensus_2_llm = consensus_similarity_from_tuples(
            parsed_results_llm,
            main_weight=main_weight,
            sub_weight=sub_weight
        )
    except Exception as e:
        print(f"Error calculating similarity score: {str(e)}")
        consensus_score_llm, consensus_1_llm, consensus_2_llm = 0, "Unknown", "Unknown"
    
    # Build result dictionary
    result = {
        'general_celltype_llm': general_celltype,
        'sub_celltype_llm': sub_celltype,
        'mixed_celltypes_llm': mixed_types,
        'consensus_score_llm': consensus_score_llm,
        'llm_generated_consensus_score_llm': llm_generated_consensus_score_llm,
        'count_consensus_1_llm': consensus_1_llm,
        'count_consensus_2_llm': consensus_2_llm,
        'unified_results_llm': results_unification_llm,
        'result_consensus_from_llm': result_consensus_from_llm
    }
    
    # Add ontology-based results if included and available
    if include_ontology and ontology_results_available:
        try:
            # Get consensus from ontology-standardized results - always use JSON tags
            result_consensus_from_oncology = _llm_call_with_retry(
                agent_judgement,
                prompt=result_unified_oncology,
                model=model,
                provider=provider,
                temperature=temperature,
                use_json_tags=True  # Always use JSON tags for all providers
            )
            
            # Extract ontology-based consensus
            general_celltype_oncology, sub_celltype_oncology, mixed_types_oncology, llm_generated_consensus_score_oncology = extract_celltypes_from_llm(
                llm_response=result_consensus_from_oncology,
                provider=provider
            )
            
            # Calculate ontology-based similarity score
            parsed_results_oncology = parse_results_to_dict(result_unified_oncology)
            consensus_score_oncology, consensus_1_oncology, consensus_2_oncology = consensus_similarity_from_tuples(
                parsed_results_oncology,
                main_weight=main_weight,
                sub_weight=sub_weight
            )
            
            # Add ontology-based results to the result dictionary
            result.update({
                'general_celltype_oncology': general_celltype_oncology,
                'sub_celltype_oncology': sub_celltype_oncology,
                'mixed_types_oncology': mixed_types_oncology,
                'consensus_score_oncology': consensus_score_oncology,
                'llm_generated_consensus_score_oncology': llm_generated_consensus_score_oncology,
                'count_consensus_1_oncology': consensus_1_oncology,
                'count_consensus_2_oncology': consensus_2_oncology,
                'unified_results_oncology': result_unified_oncology,
                'result_consensus_from_oncology': result_consensus_from_oncology
            })
        except Exception as e:
            print(f"Error in ontology-based consensus processing: {str(e)}")
            # Add default values for ontology results
            result.update({
                'general_celltype_oncology': "Error in processing",
                'sub_celltype_oncology': "Error in processing",
                'mixed_types_oncology': [],
                'consensus_score_oncology': 0,
                'llm_generated_consensus_score_oncology': 0,
                'count_consensus_1_oncology': "Unknown",
                'count_consensus_2_oncology': "Unknown",
                'unified_results_oncology': result_unified_oncology,
                'result_consensus_from_oncology': "{}"
            })
    
    return result


def process_cell_type_results(organized_results, max_workers=10, model=None, provider="openrouter", main_weight=0.5, sub_weight=0.5, temperature=None):
    # Apply agent defaults if model or temperature not specified
    if model is None or temperature is None:
        get_agent_default = _get_agent_default()
        defaults = get_agent_default("uncertainty", provider)
        if model is None:
            model = defaults["model"]
        if temperature is None:
            temperature = defaults["temperature"]

    processed_results = {}
    
    def process_single_celltype(celltype, predictions):
        # Filter out 'N/A' predictions
        valid_predictions = [pred for pred in predictions if pred != ('N/A', 'N/A')]
        
        if not valid_predictions:
            return celltype, {
                'error': 'No valid predictions',
                'input': predictions
            }

        formatted_predictions = [f"result{i+1}:{pred}" for i, pred in enumerate(valid_predictions)]
        formatted_string = ",".join(formatted_predictions)

        # Use only the unified function
        result = process_cell_type_variance_analysis_batch(
            formatted_string,
            model=model,
            provider=provider,
            main_weight=main_weight,
            sub_weight=sub_weight,
            temperature=temperature
        )
        
        return celltype, result
    
    with ThreadPoolExecutor(max_workers=max_workers) as executor:
        future_to_celltype = {executor.submit(process_single_celltype, celltype, predictions): celltype 
                              for celltype, predictions in organized_results.items()}
        
        for future in as_completed(future_to_celltype):
            celltype = future_to_celltype[future]
            celltype, result = future.result()
            processed_results[celltype] = result
    
    return processed_results


# Update the function call
def create_and_save_results_dataframe(processed_results, organized_results, output_name='processed_cell_type_results'):
    """
    Create a DataFrame from processed results and save it to a CSV file.
    
    Args:
    processed_results (dict): Dictionary of processed results by cell type.
    organized_results (dict): Dictionary of original results by cell type.
    output_name (str): Base name for the output file (without extension)
    
    Returns:
    pd.DataFrame: Processed results in a DataFrame.
    """
    # Add .csv extension if not present
    output_csv = output_name if output_name.lower().endswith('.csv') else f"{output_name}.csv"
    
    # Create a list to store the data for each row
    data = []
    
    # Check if processed_results is empty - fail instead of creating empty file
    if not processed_results:
        raise RuntimeError(
            f"\n{'='*60}\n"
            f"UNCERTAINTY QUANTIFICATION FAILED\n"
            f"{'='*60}\n"
            f"No results were processed. Cannot create output file.\n"
            f"Check that your input data and file patterns are correct.\n"
            f"{'='*60}"
        )
    
    for celltype, result in processed_results.items():
        row_data = {
            'Cell Type': celltype,
            'General Cell Type LLM': result.get('general_celltype_llm', 'Not available'),
            'Sub Cell Type LLM': result.get('sub_celltype_llm', 'Not available'),
            'Mixed Cell Types LLM': ', '.join(result.get('mixed_celltypes_llm', [])),
            'General Cell Type Oncology': result.get('general_celltype_oncology', 'Not available'),
            'Sub Cell Type Oncology': result.get('sub_celltype_oncology', 'Not available'),
            'Mixed Cell Types Oncology': ', '.join(result.get('mixed_types_oncology', [])),
            'Similarity Score LLM': result.get('consensus_score_llm', 'Not available'),
            'Similarity Score Oncology': result.get('consensus_score_oncology', 'Not available'),
            'LLM Generated Consensus Score LLM': result.get('llm_generated_consensus_score_llm', 'Not available'),
            'LLM Generated Consensus Score Oncology': result.get('llm_generated_consensus_score_oncology', 'Not available'),
            'Count Consensus General Type LLM': result.get('count_consensus_1_llm', 'Not available'),
            'Count Consensus Sub Type LLM': result.get('count_consensus_2_llm', 'Not available'),
            'Count Consensus General Type Oncology': result.get('count_consensus_1_oncology', 'Not available'),
            'Count Consensus Sub Type Oncology': result.get('count_consensus_2_oncology', 'Not available'),
            'Unified Results LLM': result.get('unified_results_llm', 'Not available'),
            'Unified Results Oncology': result.get('unified_results_oncology', 'Not available'),
            'Consensus Result LLM': result.get('result_consensus_from_llm', 'Not available'),
            'Consensus Result Oncology': result.get('result_consensus_from_oncology', 'Not available'),
            'Original Non-Unified Results': ','.join([f"result{i+1}:{pred}" for i, pred in enumerate(organized_results.get(celltype, []))])
        }
        
        # Add original results
        original_results = organized_results.get(celltype, [])
        for i, (gen, sub) in enumerate(original_results, 1):
            row_data[f'Original General Type {i}'] = gen
            row_data[f'Original Sub Type {i}'] = sub
        
        data.append(row_data)

    # Create the DataFrame
    df = pd.DataFrame(data)

    # Check if DataFrame is empty - fail instead of creating empty file
    if df.empty:
        raise RuntimeError(
            f"\n{'='*60}\n"
            f"UNCERTAINTY QUANTIFICATION FAILED\n"
            f"{'='*60}\n"
            f"All cell types failed to process. Cannot create output file.\n"
            f"{'='*60}"
        )

    # Define expected columns
    fixed_columns = ['Cell Type', 
                     'General Cell Type LLM', 'Sub Cell Type LLM', 'Mixed Cell Types LLM',
                     'General Cell Type Oncology', 'Sub Cell Type Oncology', 'Mixed Cell Types Oncology',
                     'Similarity Score LLM', 'Similarity Score Oncology',
                     'LLM Generated Consensus Score LLM', 'LLM Generated Consensus Score Oncology',
                     'Count Consensus General Type LLM', 'Count Consensus Sub Type LLM',
                     'Count Consensus General Type Oncology', 'Count Consensus Sub Type Oncology',
                     'Unified Results LLM', 'Unified Results Oncology',
                     'Consensus Result LLM', 'Consensus Result Oncology',
                     'Original Non-Unified Results']
    
    # Filter fixed columns to only include those that exist in the DataFrame
    available_fixed_columns = [col for col in fixed_columns if col in df.columns]
    
    # Get original columns
    original_columns = [col for col in df.columns if col.startswith('Original') and col != 'Original Non-Unified Results']
    
    # Reorder columns if possible
    if available_fixed_columns:
        df = df[available_fixed_columns + original_columns]

    # Save the DataFrame to a CSV file
    df.to_csv(output_csv, index=False)
    print(f"Results saved to {output_csv}")

    return df


def runCASSIA_similarity_score_batch(marker, file_pattern, output_name, celltype_column=None, max_workers=10, model=None, provider="openrouter", main_weight=0.5, sub_weight=0.5, temperature=None, generate_report=True, report_output_path=None):
    """
    Process batch results and save them to a CSV file, measuring the time taken.

    Args:
    marker_file_path (str): Path to the marker file.
    file_pattern (str): Path to pattern of result files.
    output_csv_name (str): Name of the output CSV file.
    celltype_column (str): Name of the column containing cell types in the marker file.
    max_workers (int): Maximum number of workers for parallel processing.
    model (str): Model name to use for LLM calls (defaults to provider's uncertainty default).
    provider (str): LLM provider ("openai", "anthropic", "openrouter", or a custom URL).
    main_weight (float): Weight for the main cell type in similarity calculation.
    sub_weight (float): Weight for the sub cell type in similarity calculation.
    temperature (float): Temperature for the LLM calls.
    generate_report (bool): Whether to generate an HTML report (default: True).
    report_output_path (str): Path to save the HTML report (default: 'uq_batch_report.html').
    """
    # Apply agent defaults if model or temperature not specified
    if model is None or temperature is None:
        get_agent_default = _get_agent_default()
        defaults = get_agent_default("uncertainty", provider)
        if model is None:
            model = defaults["model"]
        if temperature is None:
            temperature = defaults["temperature"]

    # Organize batch results
    organized_results = organize_batch_results(
        marker=marker,
        file_pattern=file_pattern,
        celltype_column=celltype_column
    )

    # Process cell type results
    processed_results = process_cell_type_results(organized_results, max_workers=max_workers, model=model, provider=provider, main_weight=main_weight, sub_weight=sub_weight, temperature=temperature)

    # Create and save results dataframe
    create_and_save_results_dataframe(
        processed_results,
        organized_results,
        output_name=output_name
    )

    print(f"Similarity analysis completed: {output_name}")

    # Generate HTML report if requested
    if generate_report:
        try:
            from CASSIA.reports.generate_report_uncertainty import generate_uq_batch_html_report
            # Default report path: same location as output CSV, with .html extension
            if report_output_path:
                report_path = report_output_path
            else:
                # Derive from output_name (strip .csv if present, add _report.html)
                base = output_name[:-4] if output_name.endswith('.csv') else output_name
                report_path = f"{base}_report.html"
            generate_uq_batch_html_report(
                processed_results=processed_results,
                organized_results=organized_results,
                output_path=report_path,
                model=model,
                provider=provider
            )
        except ImportError as e:
            print(f"Warning: Could not generate report - {e}")
        except Exception as e:
            print(f"Warning: Report generation failed - {e}")



def extract_cell_types_from_results_single(results):
    extracted_results = []
    for i in range(len(results)):
        if i in results and results[i] is not None:
            result = results[i][0]  # Accessing the first element of each result
            main_cell_type = result.get('main_cell_type', 'Unknown')
            sub_cell_types = result.get('sub_cell_types', [])
            first_sub_cell_type = sub_cell_types[0] if sub_cell_types else 'None'
            extracted_results.append((main_cell_type, first_sub_cell_type))
        else:
            extracted_results.append(('Failed', 'Failed'))
    return extracted_results


def parse_results_to_dict_single(results):
    """Map a list of (general, sub) pairs to result1, result2, ..."""
    return {f"result{i+1}": tuple(result) for i, result in enumerate(results)}

def extract_celltypes_from_llm_single(llm_response, provider="openai"):
    """
    Wrapper around the unified extract_celltypes_from_llm function for single analysis.

    Args:
        llm_response: The text response from the LLM
        provider: The provider that generated the response ("openai", "anthropic", "openrouter", or a custom URL)

    Returns:
        general_celltype, sub_celltype, mixed_celltypes, llm_consensus_score
    """
    # Use single_analysis=False to get all 4 return values including consensus_score
    general_celltype, sub_celltype, mixed_celltypes, consensus_score = extract_celltypes_from_llm(
        llm_response=llm_response,
        provider=provider,
        single_analysis=False
    )
    return general_celltype, sub_celltype, mixed_celltypes, consensus_score

def consensus_similarity_flexible_single(results, main_weight=0.7, sub_weight=0.3):
    general_types = [result[0] for result in results.values()]
    sub_types = [result[1] for result in results.values()]
    
    consensus_general = max(set(general_types), key=general_types.count)
    consensus_sub = max(set(sub_types), key=sub_types.count)
    
    total_score = sum(
        (main_weight if result[0] == consensus_general else 0) +
        (sub_weight if result[1] == consensus_sub else 0)
        for result in results.values()
    )
    
    similarity_score = total_score / (len(results) * (main_weight + sub_weight))
    
    return similarity_score, consensus_general, consensus_sub

def agent_judgement_single(prompt, system_prompt, model=None, provider="openrouter", temperature=None):
    """
    Wrapper around agent_judgement for single analysis operations.

    Args:
        prompt: The prompt containing cell type info for judgment
        system_prompt: Instructions for the LLM
        model: Model to use (defaults to provider's uncertainty default)
        provider: LLM provider ("openai", "anthropic", "openrouter", or a custom URL)
        temperature: Temperature for generation (0-1)

    Returns:
        The judgment result as a string
    """
    # Apply agent defaults if model or temperature not specified
    if model is None or temperature is None:
        get_agent_default = _get_agent_default()
        defaults = get_agent_default("uncertainty", provider)
        if model is None:
            model = defaults["model"]
        if temperature is None:
            temperature = defaults["temperature"]

    return agent_judgement(
        prompt=prompt,
        system_prompt=system_prompt,
        model=model,
        provider=provider,
        temperature=temperature,
        single_analysis=True,
        use_json_tags=True  # Always use JSON tags for all providers
    )

def get_cell_type_info_single(cell_type_name, ontology="CL"):
    return _lookup_cell_ontology(cell_type_name, ontology)

def standardize_cell_types_single(results):
    """Return (general, sub) pairs with ontology names where a match exists."""
    standardized_results = []
    for general_type, specific_type in results:
        # Search for standardized names
        _, general_label = get_cell_type_info_single(general_type)
        _, specific_label = get_cell_type_info_single(specific_type)
        
        # Use original names if no standardized names found
        general_label = general_label or general_type
        specific_label = specific_label or specific_type
        
        standardized_results.append((general_label, specific_label))

    return standardized_results


def format_results_single(results):
    """Write (general, sub) pairs as the text shown to the consensus model."""
    return ",".join(f"result{i}:('{general}', '{sub}')" for i, (general, sub) in enumerate(results, 1))


def runCASSIA_n_times_similarity_score(tissue, species, additional_info, temperature, marker_list, model=None, max_workers=10, n=3, provider="openrouter", main_weight=0.5, sub_weight=0.5, validator_involvement="v1", use_reference=False, generate_report=True, report_output_path=None):
    """
    Wrapper function for processing cell type analysis using any supported provider.

    Args:
        tissue (str): Tissue type
        species (str): Species type
        additional_info (str): Additional information for analysis
        temperature (float): Temperature parameter for the model
        marker_list (list): List of markers to analyze
        model (str): Model name to use (defaults to provider's uncertainty default)
        max_workers (int): Maximum number of parallel workers
        n (int): Number of analysis iterations
        provider (str): AI provider to use ('openai', 'anthropic', 'openrouter', or a custom URL)
        main_weight (float): Weight for main cell type in similarity calculation
        sub_weight (float): Weight for sub cell type in similarity calculation
        validator_involvement (str): Validator involvement level
        use_reference (bool): Whether to use reference information
        generate_report (bool): Whether to generate an HTML report (default: False)
        report_output_path (str): Path to save the HTML report (default: 'uq_report.html')

    Returns:
        dict: Analysis results including consensus types, cell types, and scores
    """
    # Apply agent defaults if model not specified
    if model is None:
        get_agent_default = _get_agent_default()
        defaults = get_agent_default("uncertainty", provider)
        model = defaults["model"]
    # System prompt for all providers
    system_prompt = '''You are a careful professional biologist, specializing in single-cell RNA-seq analysis. You will be given a series of results from a cell type annotator.
Your task is to determine the consensus cell type. The first entry of each result is the general cell type and the second entry is the subtype. You should provide the final general cell type and the subtype. Considering all results, if you think there is very strong evidence of mixed cell types, please also list them. Please give your step-by-step reasoning and the final answer. Also give a consensus score ranging from 0 to 100 to show how similar the results are. $10,000 will be rewarded for the correct answer.
Output in JSON format:
{
"final_results": [
"General cell type here",
"Sub cell type here"
],
"possible_mixed_celltypes": [
"Mixed cell type 1 here",
"Mixed cell type 2 here"
],
"consensus_score": 0-100
}

'''

    # Run initial analysis
    results = runCASSIA_n_times(n, tissue, species, additional_info, temperature, marker_list, model, max_workers=max_workers, provider=provider, validator_involvement=validator_involvement, use_reference=use_reference)
    results = extract_cell_types_from_results_single(results)
    
    # Standardize cell types
    standardized_pairs = standardize_cell_types_single(results)
    standardized_results = format_results_single(standardized_pairs)
    
    # Get consensus judgment using the unified function
    result_consensus = agent_judgement_single(
        prompt=standardized_results,
        system_prompt=system_prompt,
        model=model,
        provider=provider,
        temperature=0.3
    )
    
    # Extract consensus celltypes using the unified function (now returns 4 values including llm_consensus_score)
    general_celltype, sub_celltype, mixed_types, llm_consensus_score = extract_celltypes_from_llm_single(
        result_consensus, provider=provider
    )

    # Calculate similarity score on standardized results
    parsed_results = parse_results_to_dict_single(standardized_pairs)
    consensus_score, consensus_1, consensus_2 = consensus_similarity_flexible_single(parsed_results,main_weight=main_weight,sub_weight=sub_weight)

    final_results = {
        'unified_results': standardized_results,
        'consensus_types': (consensus_1, consensus_2),
        'general_celltype_llm': general_celltype,
        'sub_celltype_llm': sub_celltype,
        'Possible_mixed_celltypes_llm': mixed_types,
        'llm_response': result_consensus,
        'consensus_score_llm': consensus_score,  # Similarity score (0-1)
        'llm_generated_consensus_score_llm': llm_consensus_score,  # LLM consensus score (0-100)
        'similarity_score': consensus_score,
        'original_results': results
    }

    # Generate HTML report if requested
    if generate_report:
        try:
            from CASSIA.reports.generate_report_uncertainty import generate_uq_html_report
            report_path = report_output_path or 'uq_report.html'
            generate_uq_html_report(
                results=final_results,
                output_path=report_path,
                tissue=tissue,
                species=species,
                model=model,
                n_iterations=n,
                marker_list=marker_list
            )
        except ImportError as e:
            print(f"Warning: Could not generate report - {e}")
        except Exception as e:
            print(f"Warning: Report generation failed - {e}")

    return final_results

