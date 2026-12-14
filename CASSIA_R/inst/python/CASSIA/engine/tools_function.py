import pandas as pd
import json
import re
import csv
import os
import sys
import time
import logging
from concurrent.futures import ThreadPoolExecutor, as_completed
from openai import OpenAI
try:
    from CASSIA.engine.main_function_code import *
    from CASSIA.core.model_settings import ModelSettings, get_agent_default
    from CASSIA.core.proxy_config import set_proxy, get_proxy
except ImportError:
    try:
        from .main_function_code import *
        from ..core.model_settings import ModelSettings, get_agent_default
        from ..core.proxy_config import set_proxy, get_proxy
    except ImportError:
        from main_function_code import *
        from model_settings import ModelSettings, get_agent_default
        from proxy_config import set_proxy, get_proxy

import requests
import threading
import numpy as np
from importlib import resources
import datetime
import shutil
import atexit
from collections import Counter

# Suppress httpx and API client logs to reduce noise during batch operations
logging.getLogger("httpx").setLevel(logging.WARNING)
logging.getLogger("openai").setLevel(logging.WARNING)
logging.getLogger("anthropic").setLevel(logging.WARNING)

# Import CASSIA logger for actionable error messages
try:
    from CASSIA.core.logging_config import get_logger
except ImportError:
    try:
        from ..core.logging_config import get_logger
    except ImportError:
        from logging_config import get_logger

logger = get_logger(__name__)

try:
    from CASSIA.core.llm_utils import *
except ImportError:
    try:
        from ..core.llm_utils import *
    except ImportError:
        from llm_utils import *

try:
    from CASSIA.core.model_settings import resolve_model_name, get_recommended_model
except ImportError:
    try:
        from ..core.model_settings import resolve_model_name, get_recommended_model
    except ImportError:
        from model_settings import resolve_model_name, get_recommended_model

try:
    from CASSIA.core.validation import (
        validate_runCASSIA_inputs,
        validate_runCASSIA_batch_inputs,
        validate_runCASSIA_with_reference_inputs
    )
    from CASSIA.core.exceptions import CASSIAValidationError
    from CASSIA.core.api_validation import _validate_single_provider
except ImportError:
    try:
        from ..core.validation import (
            validate_runCASSIA_inputs,
            validate_runCASSIA_batch_inputs,
            validate_runCASSIA_with_reference_inputs
        )
        from ..core.exceptions import CASSIAValidationError
        from ..core.api_validation import _validate_single_provider
    except ImportError:
        from validation import (
            validate_runCASSIA_inputs,
            validate_runCASSIA_batch_inputs,
            validate_runCASSIA_with_reference_inputs
        )
        from exceptions import CASSIAValidationError
        from api_validation import _validate_single_provider

try:
    from CASSIA.agents.merging.merging_annotation import *
except ImportError:
    try:
        from ..agents.merging.merging_annotation import *
    except ImportError:
        from merging_annotation import *

try:
    from CASSIA.evaluation.cell_type_comparison import compareCelltypes
except ImportError:
    try:
        from ..evaluation.cell_type_comparison import compareCelltypes
    except ImportError:
        from cell_type_comparison import compareCelltypes

# Reference Agent for intelligent reference retrieval
try:
    from CASSIA.agents.reference_agent import ReferenceAgent, get_reference_content, format_reference_for_prompt
except ImportError:
    try:
        from ..agents.reference_agent import ReferenceAgent, get_reference_content, format_reference_for_prompt
    except ImportError:
        try:
            from reference_agent import ReferenceAgent, get_reference_content, format_reference_for_prompt
        except ImportError:
            # Reference agent not available - provide stub
            ReferenceAgent = None
            get_reference_content = None
            format_reference_for_prompt = None

# Import from extracted modules (these were previously defined locally)
try:
    from CASSIA.core.progress_tracker import BatchProgressTracker
except ImportError:
    try:
        from ..core.progress_tracker import BatchProgressTracker
    except ImportError:
        from progress_tracker import BatchProgressTracker

try:
    from CASSIA.core.utils import safe_get, natural_sort_key, write_csv
except ImportError:
    try:
        from ..core.utils import safe_get, natural_sort_key, write_csv
    except ImportError:
        from utils import safe_get, natural_sort_key, write_csv

try:
    from CASSIA.core.marker_utils import split_markers, get_top_markers, _validate_ranking_parameters, _prepare_ranking_column, _get_sort_direction, is_layered_marker_table, _resolve_marker_layers, layered_marker_inputs
except ImportError:
    try:
        from ..core.marker_utils import split_markers, get_top_markers, _validate_ranking_parameters, _prepare_ranking_column, _get_sort_direction, is_layered_marker_table, _resolve_marker_layers, layered_marker_inputs
    except ImportError:
        from marker_utils import split_markers, get_top_markers, _validate_ranking_parameters, _prepare_ranking_column, _get_sort_direction, is_layered_marker_table, _resolve_marker_layers, layered_marker_inputs

try:
    from CASSIA.core.gene_id_converter import convert_dataframe_gene_ids
except ImportError:
    try:
        from ..core.gene_id_converter import convert_dataframe_gene_ids
    except ImportError:
        from gene_id_converter import convert_dataframe_gene_ids


def _normalize_reasoning(reasoning):
    """
    Normalize reasoning parameter to dict format.

    Accepts either a string ("high", "medium", "low") or a dict.
    Converts string to dict format for internal use.

    Args:
        reasoning: String like "high" or dict like {"effort": "high"}

    Returns:
        None, or dict like {"effort": "high"}
    """
    if reasoning is None:
        return None
    if isinstance(reasoning, str):
        return {"effort": reasoning.lower()}
    return reasoning  # Already a dict


def set_openai_api_key(api_key):
    os.environ["OPENAI_API_KEY"] = api_key

def set_anthropic_api_key(api_key):
    """Set the Anthropic API key in environment variables."""
    os.environ["ANTHROPIC_API_KEY"] = api_key

def set_openrouter_api_key(api_key):
    os.environ["OPENROUTER_API_KEY"] = api_key

def set_api_key(api_key, provider="openai"):
    """
    Set the API key for the specified provider in environment variables.

    Args:
        api_key (str): The API key to set
        provider (str): The provider to set the key for ('openai', 'anthropic', 'openrouter', or a custom base URL)

    Raises:
        ValueError: If provider is not recognized
    """
    if provider.lower() == "openai":
        os.environ["OPENAI_API_KEY"] = api_key
    elif provider.lower() == "anthropic":
        os.environ["ANTHROPIC_API_KEY"] = api_key
    elif provider.lower() == "openrouter":
        os.environ["OPENROUTER_API_KEY"] = api_key
    elif provider.lower().startswith("http"):
        os.environ["CUSTOMIZED_API_KEY"] = api_key
        if "api.deepseek.com" in provider.lower():
            os.environ["DEEPSEEK_API_KEY"] = api_key
    else:
        raise ValueError("Provider must be either 'openai', 'anthropic', 'openrouter', or a base URL (http...)")


def check_formatted_output(structured_output):
    return 'main_cell_type' in structured_output and 'sub_cell_types' in structured_output


def rerun_formatting_agent(agent, full_conversation_history):
    full_text = "\n\n".join([f"{role}: {message}" for role, message in full_conversation_history])
    formatted_result = agent(full_text, "user")
    return extract_json_from_reply(formatted_result)


def _run_core_analysis(model, temperature, marker_list, tissue, species, additional_info, provider, validator_involvement, reasoning=None):
    """
    Internal helper that runs the actual LLM analysis.

    Args:
        reasoning: Optional reasoning configuration for models that support it.

    Returns:
        tuple: (analysis_result, conversation_history)
    """
    if provider.lower() == "openai":
        return run_cell_type_analysis(model, temperature, marker_list, tissue, species, additional_info, validator_involvement, reasoning=reasoning)
    elif provider.lower() == "anthropic":
        return run_cell_type_analysis_claude(model, temperature, marker_list, tissue, species, additional_info, validator_involvement, reasoning=reasoning)
    elif provider.lower() == "openrouter":
        return run_cell_type_analysis_openrouter(model, temperature, marker_list, tissue, species, additional_info, validator_involvement, reasoning=reasoning)
    elif provider.lower().startswith("http"):
        is_deepseek = "api.deepseek.com" in provider.lower()
        api_key = (
            os.environ.get("DEEPSEEK_API_KEY") if is_deepseek else None
        ) or os.environ.get("CUSTOMIZED_API_KEY")
        # For localhost URLs, API key is optional (local LLMs like Ollama don't need auth)
        is_localhost = any(x in provider.lower() for x in ["localhost", "127.0.0.1"])
        if not api_key:
            if is_localhost:
                api_key = "ollama"  # Placeholder for local LLMs
            else:
                env_hint = "DEEPSEEK_API_KEY or CUSTOMIZED_API_KEY" if is_deepseek else "CUSTOMIZED_API_KEY"
                raise ValueError(f"{env_hint} environment variable is not set. Please call set_api_key with your API key and provider (base URL).")
        return run_cell_type_analysis_custom(
            base_url=provider,
            api_key=api_key,
            model=model,
            temperature=temperature,
            marker_list=marker_list,
            tissue=tissue,
            species=species,
            additional_info=additional_info,
            validator_involvement=validator_involvement,
            reasoning=reasoning
        )
    else:
        raise ValueError("Provider must be either 'openai', 'anthropic', 'openrouter', or a base URL (http...)")


def runCASSIA(
    model=None,
    temperature=None,
    marker_list=None,
    tissue="lung",
    species="human",
    additional_info=None,
    provider="openrouter",
    validator_involvement="v1",
    reasoning=None,
    # Reference parameters (optional, default off for backward compatibility)
    use_reference=False,
    reference_provider=None,
    reference_model=None,
    reference_cell_type_hint=None,
    verbose=False,
    # Proxy parameter for regions where US API providers are blocked
    proxy=None,
    # Annotation workflow mode
    mode="standard",
    cluster_name=None,
    output_name=None,
    boost_iterations=5,
):
    """
    Run cell type analysis using OpenAI, Anthropic, OpenRouter, or a custom OpenAI-compatible provider.

    Optionally enhances analysis with intelligent reference retrieval based on marker complexity.

    Args:
        model (str): Model name to use
        temperature (float): Temperature parameter for the model
        marker_list (list): List of markers to analyze
        tissue (str): Tissue type
        species (str): Species type
        additional_info (str): Additional information for the analysis
        provider (str): AI provider to use ('openai', 'anthropic', 'openrouter', or a base URL)
        validator_involvement (str): Validator involvement level ('v1', 'v0', etc.)
        reasoning (str or dict): Optional reasoning effort for models that support it.
            Controls how much the model "thinks" before responding.
            Simple: "high", "medium", or "low"
            Dict: {"effort": "high|medium|low"} (for advanced use)
            Supported models: OpenAI GPT-5 series, Anthropic Claude Opus 4.5, compatible via OpenRouter.
        use_reference (bool): Whether to use reference retrieval (default: False).
            When True, a single LLM call infers the preliminary cell type and
            selects the most relevant reference files from the router.
        reference_provider (str): Provider for reference selection (default: same as provider)
        reference_model (str): Model for reference selection (default: fast model)
        reference_cell_type_hint (str): Optional parent-lineage hint passed to the
            selector (e.g. "macrophage" when sub-clustering macrophages). Default: None.
        verbose (bool): Print reference retrieval info (default: False)
        proxy (str): Proxy preset for regions where US API providers are blocked.
            Set to "china" to route all API calls through a Cloudflare Worker proxy.
            Users still provide their own API keys (BYOK). Default: None (direct connection).
        mode (str): Annotation workflow. ``"standard"`` preserves the original
            CASSIA workflow; ``"fused_boost"`` runs direct Fused Boost v2. In
            Fused Boost mode, ``marker_list`` must be a raw target-vs-rest marker
            table (DataFrame or CSV path), not a simple gene list.
        cluster_name (str): Cluster to annotate from the raw marker table. Required
            when ``mode="fused_boost"``.
        output_name (str): Optional output base name for Fused Boost artifacts.
            Defaults to ``cassia_boost_<cluster_name>``.
        boost_iterations (int): Maximum active marker-query rounds (default: 5).

    Returns:
        In ``mode="standard"``, returns ``(analysis_result, conversation_history,
        reference_info)``. In ``mode="fused_boost"``, returns a dictionary
        containing the final annotation, reports, marker queries, usage, and cost metadata.

    Raises:
        CASSIAValidationError: If input validation fails
    """
    # Activate proxy if specified (e.g., proxy="china" for China users)
    previous_proxy = get_proxy()
    if proxy is not None:
        set_proxy(proxy)

    try:
        if mode not in {"standard", "fused_boost"}:
            raise ValueError("mode must be 'standard' or 'fused_boost'")
        if mode == "fused_boost":
            if use_reference:
                raise ValueError("mode='fused_boost' cannot be combined with use_reference=True")
            if cluster_name is None or str(cluster_name).strip() == "":
                raise ValueError("cluster_name is required when mode='fused_boost'")
            if marker_list is None:
                raise ValueError(
                    "marker_list must be a raw target-vs-rest marker table or CSV path "
                    "when mode='fused_boost'"
                )
            try:
                from CASSIA.agents.annotation_boost.fused_annotation_boost import run_fused_boost
            except ImportError:
                from ..agents.annotation_boost.fused_annotation_boost import run_fused_boost

            dataset_context = " ".join(
                value for value in (str(species).strip(), str(tissue).strip()) if value
            )
            if additional_info:
                dataset_context = f"{dataset_context}. {additional_info}" if dataset_context else additional_info
            cluster_text = str(cluster_name)
            safe_cluster = re.sub(r"[^A-Za-z0-9_.-]+", "_", cluster_text).strip("._") or "cluster"
            return run_fused_boost(
                marker=marker_list,
                cluster_name=cluster_text,
                major_cluster_info=dataset_context,
                output_name=output_name or f"cassia_{safe_cluster}",
                num_iterations=boost_iterations,
                model=model,
                provider=provider,
                temperature=0 if temperature is None else temperature,
                species=species,
                reasoning=reasoning,
            )

        return _runCASSIA_inner(
            model=model, temperature=temperature, marker_list=marker_list,
            tissue=tissue, species=species, additional_info=additional_info,
            provider=provider, validator_involvement=validator_involvement,
            reasoning=reasoning, use_reference=use_reference,
            reference_provider=reference_provider, reference_model=reference_model,
            reference_cell_type_hint=reference_cell_type_hint,
            verbose=verbose
        )
    finally:
        # Always restore previous proxy state
        if proxy is not None:
            set_proxy(previous_proxy)


def _runCASSIA_inner(
    model=None, temperature=None, marker_list=None,
    tissue="lung", species="human", additional_info=None,
    provider="openrouter", validator_involvement="v1", reasoning=None,
    use_reference=False, reference_provider=None, reference_model=None,
    reference_cell_type_hint=None, verbose=False
):
    """Internal implementation of runCASSIA (proxy is already set by the caller)."""
    # Normalize reasoning parameter (accept string or dict)
    reasoning = _normalize_reasoning(reasoning)

    # Apply agent defaults if model or temperature not specified
    if model is None or temperature is None:
        defaults = get_agent_default("annotation", provider)
        if model is None:
            model = defaults["model"]
        if temperature is None:
            temperature = defaults["temperature"]

    # Validate all inputs early (fail-fast)
    validated = validate_runCASSIA_inputs(
        model=model,
        temperature=temperature,
        marker_list=marker_list,
        tissue=tissue,
        species=species,
        provider=provider,
        additional_info=additional_info,
        validator_involvement=validator_involvement
    )

    # Use validated values (some may be normalized)
    marker_list = validated['marker_list']
    temperature = validated['temperature']
    tissue = validated['tissue']
    species = validated['species']
    provider = validated['provider']
    model = validated['model']
    validator_involvement = validated['validator_involvement']

    # Resolve fuzzy model names to full model names (e.g., "gpt" -> "gpt-6.1-terra")
    settings = ModelSettings()
    model, provider = settings.resolve_model_name(model, provider, verbose=False)

    # Check free API availability for single cluster
    try:
        from CASSIA.core.free_api import is_using_free_api, get_remaining_free_clusters, MAX_FREE_CLUSTERS

        if is_using_free_api(provider):
            remaining = get_remaining_free_clusters()
            if remaining <= 0:
                raise ValueError(
                    f"\n{'='*60}\n"
                    f"FREE API LIMIT REACHED\n"
                    f"{'='*60}\n"
                    f"You have used all {MAX_FREE_CLUSTERS} free cluster annotations.\n\n"
                    f"To continue, set your own API key:\n"
                    f"  CASSIA.set_api_key('{provider}', 'your-key')\n"
                    f"{'='*60}"
                )
            if verbose:
                print(f"[CASSIA] Using free API access "
                      f"({remaining - 1} free cluster annotation(s) remaining after this call)")
    except ImportError:
        pass

    # Initialize reference_info (always returned)
    reference_info = {
        "reference_used": False,
        "preliminary_cell_type": None,
        "cell_type_range": [],
        "references_used": [],
        "reason": ""
    }

    # If reference is disabled, run standard analysis
    if not use_reference:
        reference_info["reason"] = "Reference disabled (use_reference=False)"
        result, history = _run_core_analysis(
            model, temperature, marker_list, tissue, species,
            additional_info, provider, validator_involvement, reasoning=reasoning
        )
        return result, history, reference_info

    # Reference is enabled - check if ReferenceAgent is available
    if ReferenceAgent is None:
        if verbose:
            logger.warning("Reference agent not available. Running without reference.")
        reference_info["reason"] = "Reference agent not available"
        result, history = _run_core_analysis(
            model, temperature, marker_list, tissue, species,
            additional_info, provider, validator_involvement, reasoning=reasoning
        )
        return result, history, reference_info

    # Initialize reference agent
    ref_provider = reference_provider or provider
    ref_agent = ReferenceAgent(provider=ref_provider, model=reference_model)

    # Get reference content
    if verbose:
        print("Analyzing markers for reference retrieval...")

    ref_result = ref_agent.get_reference_for_markers(
        markers=marker_list[:20] if marker_list else [],
        tissue=tissue,
        species=species,
        cell_type_hint=reference_cell_type_hint,
    )

    reference_info["preliminary_cell_type"] = ref_result.get("preliminary_cell_type")
    reference_info["cell_type_range"] = ref_result.get("cell_type_range", [])

    # Determine if reference should be used
    if ref_result.get("should_use_reference") and ref_result.get("content"):
        reference_info["reference_used"] = True
        reference_info["references_used"] = ref_result.get("references_used", [])
        reference_info["reason"] = ref_result.get("reasoning", "Reference retrieved")

        if verbose:
            print(f"  Preliminary cell type: {reference_info['preliminary_cell_type']}")
            print(f"  References used: {', '.join(reference_info['references_used'])}")

        # Format reference for injection
        reference_content = format_reference_for_prompt(ref_result)

        # Combine with existing additional_info
        if additional_info:
            combined_info = f"{additional_info}\n\n{reference_content}"
        else:
            combined_info = reference_content
    else:
        reference_info["reason"] = ref_result.get("reasoning", "Reference not needed")
        combined_info = additional_info

        if verbose:
            print(f"  Reference not needed. {reference_info['reason']}")

    # Run analysis with (possibly enhanced) additional_info
    result, history = _run_core_analysis(
        model, temperature, marker_list, tissue, species,
        combined_info, provider, validator_involvement, reasoning=reasoning
    )

    return result, history, reference_info


def runCASSIA_with_reference(*args, **kwargs):
    """
    DEPRECATED: Use runCASSIA(use_reference=True) instead.

    This function is kept for backward compatibility and will be removed in a future version.
    """
    import warnings
    warnings.warn(
        "runCASSIA_with_reference is deprecated. Use runCASSIA(use_reference=True) instead.",
        DeprecationWarning,
        stacklevel=2
    )
    # Set use_reference=True and verbose=True (original defaults)
    kwargs.setdefault('use_reference', True)
    kwargs.setdefault('verbose', True)
    return runCASSIA(*args, **kwargs)


class _AuthErrorTracker:
    """
    Track authentication errors across parallel workers to enable fail-fast behavior.

    When multiple workers hit the same authentication error (e.g., invalid API key),
    this tracker detects the pattern and signals remaining workers to abort early,
    preventing repetitive error messages and wasted processing time.
    """

    def __init__(self, threshold=2):
        """
        Initialize the tracker.

        Args:
            threshold: Number of auth errors before triggering abort (default: 2)
        """
        self.count = 0
        self.lock = threading.Lock()
        self.threshold = threshold
        self.should_abort = False
        self.logged_abort = False
        self.first_error = None

    def record_auth_error(self, error_msg: str = None):
        """Record an authentication error and check if we should abort."""
        with self.lock:
            self.count += 1
            if self.first_error is None and error_msg:
                self.first_error = error_msg
            if self.count >= self.threshold:
                self.should_abort = True
            return self.should_abort

    def check_abort(self):
        """Check if processing should be aborted."""
        with self.lock:
            return self.should_abort

    def mark_logged(self):
        """Mark that the abort message has been logged (to prevent duplicates)."""
        with self.lock:
            was_logged = self.logged_abort
            self.logged_abort = True
            return was_logged  # Return True if already logged


def runCASSIA_batch(
    marker,
    output_name="cell_type_analysis_results.json",
    n_genes=50,
    model=None,
    temperature=None,
    tissue="lung",
    species="human",
    additional_info=None,
    celltype_column=None,
    gene_column_name=None,
    max_workers=10,
    provider="openrouter",
    max_retries=1,
    ranking_method="avg_log2FC",
    ascending=None,
    marker_filters=None,
    marker_layers=None,
    include_parent_name=False,
    validator_involvement="v1",
    reasoning=None,
    # Reference parameters (NEW)
    use_reference=False,
    reference_model=None,
    reference_cell_type_hint=None,
    verbose=True,
    # API validation parameters
    validate_api_key_before_start=True,
    # Gene ID conversion
    auto_convert_ids=True,
    # Proxy parameter for regions where US API providers are blocked
    proxy=None
):
    """
    Run cell type analysis on multiple clusters in parallel.

    Optionally uses intelligent per-cluster reference retrieval based on marker complexity.

    Args:
        marker: Input marker data (pandas DataFrame or path to CSV file)
        output_name (str): Base name for output files
        n_genes (int): Number of top genes to extract per cluster
        model (str): Model name to use for analysis
        temperature (float): Temperature parameter for the model
        tissue (str): Tissue type being analyzed
        species (str): Species being analyzed
        additional_info (str): Additional information for analysis
        celltype_column (str): Column name containing cell type names (default: first column)
        gene_column_name (str): Column name containing gene markers (default: second column)
        max_workers (int): Maximum number of parallel workers
        provider (str): AI provider to use ('openai', 'anthropic', 'openrouter', or base URL)
        max_retries (int): Maximum number of retries for failed analyses
        ranking_method (str): Method to rank genes. One of 'avg_log2FC' (default),
            'p_val_adj', 'pct_diff', 'Score', 'logfc_pval' (avg_log2FC * -log10(p_val_adj)),
            'rank_product' (mean rank of avg_log2FC, p_val_adj and pct_diff),
            'specificity' (avg_log2FC down-weighted for genes that mark many clusters),
            or 'auc' (needs an AUC column, e.g. from presto::wilcoxauc).
        ascending (bool): Sort direction (None uses default for each method)
        marker_filters (dict): Filters applied before ranking. Keys: 'max_p_val_adj'
            (default 0.05), 'min_log2fc' (default 0.25), 'min_pct' (default 0.1).
            Set a key to None to switch that filter off, or pass False to rank all genes.
        marker_layers (list): For layered marker tables (from compute_subcluster_marker_sets
            or compute_hierarchical_marker_sets), which layers to use and in what order:
            any of 'target_vs_background' (lineage), 'local' (subtype), 'global_relabel'.
            Default: every layer present. Each cluster gets a merged marker list plus a
            labeled breakdown of the layers in the prompt.
        include_parent_name (bool): For layered marker tables, also name each
            subcluster's parent population in the prompt (default: False). Turn on only
            when the parent labels are trusted broad lineages; a wrong or overly specific
            parent name pulls subclusters toward it.
        validator_involvement (str): Validator involvement level ('v1', 'v0', etc.)
        reasoning (str or dict): Optional reasoning effort for models that support it.
            Controls how much the model "thinks" before responding.
            Simple: "high", "medium", or "low"
            Dict: {"effort": "high|medium|low"} (for advanced use)
            Supported: OpenAI GPT-5, Anthropic Claude Opus 4.5, compatible via OpenRouter.
        use_reference (bool): Whether to use reference retrieval per cluster (default: False).
            A single LLM call per cluster picks the relevant reference files from the router.
        reference_model (str): Model for reference selection (default: fast model)
        reference_cell_type_hint (str): Optional parent-lineage hint applied to every
            cluster (e.g. "macrophage" when sub-clustering macrophages). Default: None.
        verbose (bool): Print progress information (default: True)
        validate_api_key_before_start (bool): Validate API key before starting batch processing.
            If True (default), makes a minimal test API call to verify the key works before
            processing any clusters. This prevents confusing error spam when the key is invalid.
            Set to False to skip validation (e.g., for custom HTTP endpoints or performance).
        auto_convert_ids (bool): Automatically convert Ensembl/Entrez gene IDs to gene symbols.
            If True (default), detects and converts IDs in the marker data before processing.
            Requires the 'mygene' package to be installed for conversion.
        proxy (str): Proxy preset for regions where US API providers are blocked.
            Set to "china" to route all API calls through a Cloudflare Worker proxy.
            Users still provide their own API keys (BYOK). Default: None (direct connection).

    Returns:
        dict: Results dictionary containing analysis results for each cell type

    Raises:
        CASSIAValidationError: If input validation fails
        ValueError: If API key validation fails (when validate_api_key_before_start=True)
    """
    # Activate proxy if specified (e.g., proxy="china" for China users)
    previous_proxy = get_proxy()
    if proxy is not None:
        set_proxy(proxy)

    try:
        return _runCASSIA_batch_inner(
            marker=marker, output_name=output_name, n_genes=n_genes,
            model=model, temperature=temperature, tissue=tissue, species=species,
            additional_info=additional_info, celltype_column=celltype_column,
            gene_column_name=gene_column_name, max_workers=max_workers,
            provider=provider, max_retries=max_retries, ranking_method=ranking_method,
            ascending=ascending, marker_filters=marker_filters,
            marker_layers=marker_layers, include_parent_name=include_parent_name,
            validator_involvement=validator_involvement,
            reasoning=reasoning, use_reference=use_reference,
            reference_model=reference_model,
            reference_cell_type_hint=reference_cell_type_hint,
            verbose=verbose,
            validate_api_key_before_start=validate_api_key_before_start,
            auto_convert_ids=auto_convert_ids
        )
    finally:
        # Always restore previous proxy state
        if proxy is not None:
            set_proxy(previous_proxy)


def _runCASSIA_batch_inner(
    marker, output_name="cell_type_analysis_results.json", n_genes=50,
    model=None, temperature=None, tissue="lung", species="human",
    additional_info=None, celltype_column=None, gene_column_name=None,
    max_workers=10, provider="openrouter", max_retries=1,
    ranking_method="avg_log2FC", ascending=None, marker_filters=None,
    marker_layers=None, include_parent_name=False, validator_involvement="v1",
    reasoning=None, use_reference=False, reference_model=None,
    reference_cell_type_hint=None, verbose=True,
    validate_api_key_before_start=True, auto_convert_ids=True
):
    """Internal implementation of runCASSIA_batch (proxy is already set by the caller)."""
    # Normalize reasoning parameter (accept string or dict)
    reasoning = _normalize_reasoning(reasoning)

    # Apply agent defaults if model or temperature not specified
    if model is None or temperature is None:
        defaults = get_agent_default("annotation", provider)
        if model is None:
            model = defaults["model"]
        if temperature is None:
            temperature = defaults["temperature"]

    # Validate all inputs early (fail-fast)
    validated = validate_runCASSIA_batch_inputs(
        marker=marker,
        output_name=output_name,
        n_genes=n_genes,
        model=model,
        temperature=temperature,
        tissue=tissue,
        species=species,
        max_workers=max_workers,
        provider=provider,
        max_retries=max_retries,
        ranking_method=ranking_method,
        validator_involvement=validator_involvement
    )

    # Use validated values
    marker = validated['marker']
    temperature = validated['temperature']
    tissue = validated['tissue']
    species = validated['species']
    provider = validated['provider']
    model = validated['model']
    n_genes = validated['n_genes']
    max_workers = validated['max_workers']
    max_retries = validated['max_retries']
    ranking_method = validated['ranking_method']
    validator_involvement = validated['validator_involvement']

    # Resolve fuzzy model names ONCE before batch starts (e.g., "gpt" -> "gpt-6.1-terra")
    settings = ModelSettings()
    model, provider = settings.resolve_model_name(model, provider, verbose=True)

    # Pre-validate API key before starting batch processing
    if validate_api_key_before_start and not provider.lower().startswith("http"):
        if verbose:
            print("Validating API key...")
        is_valid, error_msg = _validate_single_provider(provider, api_key=None, force_revalidate=False, verbose=False)
        if not is_valid:
            raise ValueError(
                f"\n{'='*60}\n"
                f"API KEY VALIDATION FAILED\n"
                f"{'='*60}\n"
                f"Provider: {provider}\n"
                f"Error: {error_msg}\n\n"
                f"How to fix:\n"
                f"  CASSIA.set_api_key('{provider}', 'your-api-key')\n"
                f"{'='*60}"
            )
        if verbose:
            print(f"API key validated successfully for {provider}\n")

    # Load the dataframe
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
    # Pre-processed data characteristics:
    # 1. Has 2 columns after dropping index
    # 2. OR has a column containing comma-separated values (marker lists)
    def _is_preformatted_markers(df):
        """Check if dataframe is already in pre-processed format."""
        # Simple check: 2 columns = pre-processed
        if len(df.columns) == 2:
            return True
        # Check if any column contains comma-separated marker lists
        # (characteristic of pre-processed data)
        for col in df.columns:
            sample = df[col].dropna().head(3)
            if len(sample) > 0:
                # Check if values contain commas (marker lists)
                has_commas = sample.astype(str).str.contains(',').any()
                if has_commas:
                    # Verify it's not a numeric column with commas
                    # Marker lists have multiple gene names separated by commas
                    first_val = str(sample.iloc[0])
                    if ',' in first_val and len(first_val.split(',')) > 3:
                        return True
        return False

    # Layered marker tables (several labeled marker lists per cluster) get a merged
    # marker list plus a labeled per-layer breakdown in each cluster's prompt.
    layered_context = {}
    if is_layered_marker_table(df):
        layers = _resolve_marker_layers(df, marker_layers)
        cluster_col = celltype_column or ("cluster" if "cluster" in df.columns else df.columns[0])
        print(f"Using layered marker table with layers: {', '.join(layers)}")
        collapsed = []
        for _, row in df.iterrows():
            merged, context = layered_marker_inputs(
                row, layers, n_genes=n_genes, include_parent_name=include_parent_name
            )
            layered_context[str(row[cluster_col])] = context
            collapsed.append({"cluster": row[cluster_col], "markers": ",".join(merged)})
        df = pd.DataFrame(collapsed, columns=["cluster", "markers"])
        celltype_column, gene_column_name = "cluster", "markers"
    # Check if dataframe needs processing or is already pre-processed
    elif _is_preformatted_markers(df):
        print("Using input dataframe directly as it appears to be pre-processed (cell type + markers format)")
    else:
        print("Processing input dataframe to get top markers")
        df = get_top_markers(df, n_genes=n_genes, ranking_method=ranking_method,
                             ascending=ascending, marker_filters=marker_filters)

    # If celltype_column is not specified, use the first column
    if celltype_column is None:
        celltype_column = df.columns[0]

    # If gene_column_name is not specified, use the second column
    if gene_column_name is None:
        gene_column_name = df.columns[1]

    # Auto-convert Ensembl/Entrez IDs to gene symbols if enabled
    if auto_convert_ids:
        df, conversion_info = convert_dataframe_gene_ids(
            df,
            gene_column=gene_column_name,
            species=species,
            auto_convert=True,
            verbose=verbose
        )

    # Check if reference agent is available when requested
    if use_reference and ReferenceAgent is None:
        if verbose:
            print("Warning: Reference agent not available. Running without reference retrieval.")
        use_reference = False

    # Initialize progress tracker
    total_clusters = len(df)

    # Check if using free API and apply lifetime cluster limit
    _using_free_api = False
    try:
        from CASSIA.core.free_api import (
            is_using_free_api, MAX_FREE_CLUSTERS,
            get_remaining_free_clusters, _thread_local, clear_free_api_cache
        )

        if is_using_free_api(provider):
            _using_free_api = True
            remaining = get_remaining_free_clusters()

            if remaining <= 0:
                print(
                    f"\n{'='*60}\n"
                    f"FREE API LIMIT REACHED\n"
                    f"{'='*60}\n"
                    f"You have used all {MAX_FREE_CLUSTERS} free cluster annotations.\n"
                    f"No clusters will be processed.\n\n"
                    f"To use CASSIA, set your own API key:\n"
                    f"  CASSIA.set_api_key('{provider}', 'your-key')\n"
                    f"{'='*60}"
                )
                return

            all_cluster_names = df[celltype_column].tolist()

            if total_clusters > remaining:
                # Auto-select only the first 'remaining' clusters
                selected_names = all_cluster_names[:remaining]
                skipped_names = all_cluster_names[remaining:]
                df = df.head(remaining)
                total_clusters = remaining

                skipped_display = ', '.join(str(c) for c in skipped_names[:5])
                if len(skipped_names) > 5:
                    skipped_display += '...'

                print(
                    f"\n{'='*60}\n"
                    f"CASSIA FREE TIER\n"
                    f"{'='*60}\n"
                    f"You have {remaining} of {MAX_FREE_CLUSTERS} free cluster "
                    f"annotations remaining.\n"
                    f"Annotating the first {remaining} cluster(s):\n"
                    f"  {', '.join(str(c) for c in selected_names)}\n\n"
                    f"Skipping {len(skipped_names)} cluster(s):\n"
                    f"  {skipped_display}\n\n"
                    f"To annotate all clusters, set your own API key:\n"
                    f"  CASSIA.set_api_key('{provider}', 'your-key')\n"
                    f"{'='*60}\n"
                )
            else:
                if verbose:
                    print(f"[CASSIA] Using free API access "
                          f"({total_clusters} of {remaining} remaining free "
                          f"annotations will be used)")

            # Store cluster count in thread-local for get_free_api_key
            _thread_local.num_clusters = total_clusters
            # Clear cache so the server gets the correct num_clusters
            clear_free_api_cache()
    except ImportError:
        pass  # free_api module not available, skip check

    tracker = BatchProgressTracker(total_clusters)

    ref_status = "with reference retrieval" if use_reference else ""
    if verbose:
        print(f"\nStarting analysis of {total_clusters} clusters {ref_status} with {max_workers} parallel workers...\n")

    # Track reference usage statistics
    reference_stats = {'used': 0, 'not_needed': 0, 'errors': 0}
    stats_lock = threading.Lock()

    # Initialize auth error tracker for fail-fast behavior
    auth_tracker = _AuthErrorTracker(threshold=2)

    def analyze_cell_type(cell_type, marker_list):
        # Check if we should abort due to repeated auth errors
        if auth_tracker.check_abort():
            tracker.start_task(cell_type)
            tracker.complete_task(cell_type)
            return cell_type, None, None, None  # Skip this task

        tracker.start_task(cell_type)
        for attempt in range(max_retries + 1):
            try:
                cluster_info = additional_info
                layer_text = layered_context.get(str(cell_type))
                if layer_text:
                    cluster_info = f"{additional_info}\n\n{layer_text}" if additional_info else layer_text
                result, conversation_history, ref_info = runCASSIA(
                    model=model,
                    temperature=temperature,
                    marker_list=marker_list,
                    tissue=tissue,
                    species=species,
                    additional_info=cluster_info,
                    provider=provider,
                    validator_involvement=validator_involvement,
                    reasoning=reasoning,
                    use_reference=use_reference,
                    reference_model=reference_model,
                    reference_cell_type_hint=reference_cell_type_hint,
                    verbose=False  # Suppress per-cluster verbose output
                )
                # Add the number of markers and marker list to the result
                result['num_markers'] = len(marker_list)
                result['marker_list'] = marker_list
                result['reference_info'] = ref_info

                # Track reference statistics
                with stats_lock:
                    if ref_info.get('reference_used'):
                        reference_stats['used'] += 1
                    else:
                        reference_stats['not_needed'] += 1

                tracker.complete_task(cell_type)
                return cell_type, result, conversation_history, ref_info
            except Exception as exc:
                # Don't retry authentication errors - use fail-fast
                error_str = str(exc).lower()
                if "401" in str(exc) or "api key" in error_str or "authentication" in error_str or "unauthorized" in error_str:
                    tracker.complete_task(cell_type)  # Remove from active even on failure

                    # Record error and check if we should trigger fail-fast
                    should_abort = auth_tracker.record_auth_error(str(exc))

                    # Only log ONCE when we hit the abort threshold (not for every cluster)
                    if should_abort and not auth_tracker.mark_logged():
                        print(
                            f"\n{'='*60}\n"
                            f"AUTHENTICATION ERROR - Stopping batch processing\n"
                            f"{'='*60}\n"
                            f"Multiple clusters failed with authentication errors.\n"
                            f"Remaining clusters will be skipped.\n\n"
                            f"How to fix:\n"
                            f"  CASSIA.set_api_key('{provider}', 'your-api-key')\n"
                            f"{'='*60}\n"
                        )
                    raise exc

                # For other errors, retry if attempts remain
                if attempt < max_retries:
                    wait_time = 2 ** attempt  # Exponential backoff: 1s, 2s, 4s...
                    logger.warning(
                        f"API call failed for cluster '{cell_type}' (attempt {attempt+1}/{max_retries+1}). "
                        f"Retrying in {wait_time}s... "
                        f"If this keeps happening, check your API key or try a different model. "
                        f"Error: {exc}"
                    )
                    time.sleep(wait_time)
                else:
                    tracker.complete_task(cell_type)  # Remove from active on final failure
                    with stats_lock:
                        reference_stats['errors'] += 1
                    logger.error(
                        f"All {max_retries+1} attempts failed for cluster '{cell_type}'. "
                        f"Consider using a different model or reducing max_workers. "
                        f"Error: {exc}"
                    )
                    raise exc

    results = {}
    failed_analyses = []  # Track failed cell types for reporting

    # Use ThreadPoolExecutor for parallel processing
    with ThreadPoolExecutor(max_workers=max_workers) as executor:
        # Submit all tasks
        future_to_celltype = {executor.submit(analyze_cell_type, row[celltype_column], split_markers(row[gene_column_name])): row[celltype_column] for _, row in df.iterrows()}

        # Process completed tasks
        for future in as_completed(future_to_celltype):
            cell_type = future_to_celltype[future]
            try:
                cell_type, result, conversation_history, ref_info = future.result()
                if result:
                    results[cell_type] = {
                        "analysis_result": result,
                        "conversation_history": conversation_history,
                        "iterations": result.get("iterations", 1),
                        "reference_info": ref_info
                    }
            except Exception as exc:
                failed_analyses.append((cell_type, str(exc)))

    # Finalize progress display
    tracker.finish()

    # Report any failures with categorization
    if failed_analyses:
        # Categorize errors
        auth_errors = []
        other_errors = []
        for cell_type, error in failed_analyses:
            error_lower = error.lower()
            if "401" in error or "unauthorized" in error_lower or "api key" in error_lower or "authentication" in error_lower:
                auth_errors.append((cell_type, error))
            else:
                other_errors.append((cell_type, error))

        # Show consolidated auth error message (not individual cluster errors)
        if auth_errors:
            print(f"\n{'='*60}")
            print(f"AUTHENTICATION ERROR - {len(auth_errors)} cluster(s) failed")
            print(f"{'='*60}")
            print(f"Your API key appears to be invalid or not set.")
            print(f"\nHow to fix:")
            print(f"  CASSIA.set_api_key('{provider}', 'your-api-key')")
            print(f"{'='*60}\n")

        # Show other errors with details (limit to 5)
        if other_errors:
            print(f"\nWarning: {len(other_errors)} other error(s):")
            for cell_type, error in other_errors[:5]:
                print(f"  - {cell_type}: {error[:80]}{'...' if len(error) > 80 else ''}")
            if len(other_errors) > 5:
                print(f"  ... and {len(other_errors) - 5} more")
            print()

    # Check if ALL clusters failed - total failure means no output files
    successful_results = [r for r in results.values() if r is not None]
    if len(successful_results) == 0 and len(failed_analyses) > 0:
        # Categorize for error message
        auth_errors = [e for e in failed_analyses if "401" in e[1] or "unauthorized" in e[1].lower() or "api key" in e[1].lower() or "authentication" in e[1].lower()]

        if auth_errors:
            raise RuntimeError(
                f"\n{'='*60}\n"
                f"BATCH PROCESSING FAILED - All {len(failed_analyses)} clusters failed\n"
                f"{'='*60}\n"
                f"Cause: Authentication error\n"
                f"Fix: CASSIA.set_api_key('{provider}', 'your-api-key')\n"
                f"{'='*60}"
            )
        else:
            error_sample = failed_analyses[0][1][:200] if failed_analyses else "Unknown"
            raise RuntimeError(
                f"\n{'='*60}\n"
                f"BATCH PROCESSING FAILED - All {len(failed_analyses)} clusters failed\n"
                f"{'='*60}\n"
                f"Sample error: {error_sample}\n"
                f"{'='*60}"
            )

    # Report reference statistics if reference was used
    if use_reference and verbose:
        print(f"\nReference retrieval statistics:")
        print(f"  - Used: {reference_stats['used']}")
        print(f"  - Not needed: {reference_stats['not_needed']}")
        if reference_stats['errors'] > 0:
            print(f"  - Errors: {reference_stats['errors']}")
        print()

    print("All analyses completed. Preparing output files.")

    # Prepare data for CSV, JSON conversation history, and HTML report

    full_data_for_html = []  # Keep raw conversation history with newlines for HTML
    summary_data = []
    conversation_history_json = {}  # Structured conversation history for JSON file

    for true_cell_type, details in results.items():
        main_cell_type = safe_get(details, 'analysis_result', 'main_cell_type')
        sub_cell_types = ', '.join(safe_get(details, 'analysis_result', 'sub_cell_types') or [])
        possible_mixed_cell_types = ', '.join(safe_get(details, 'analysis_result', 'possible_mixed_cell_types') or [])
        marker_number = safe_get(details, 'analysis_result', 'num_markers')
        marker_list = ', '.join(safe_get(details, 'analysis_result', 'marker_list') or [])
        iterations = safe_get(details, 'analysis_result', 'iterations')

        # Extract reference info if available
        ref_info = details.get('reference_info', {})
        ref_used = "Yes" if ref_info.get('reference_used') else "No"
        ref_preliminary = ref_info.get('preliminary_cell_type', '') or ''
        ref_files = ', '.join(ref_info.get('references_used', []) or [])

        # Build structured conversation history (single source of truth for JSON and HTML)
        conversation_entries = safe_get(details, 'conversation_history') or []
        cluster_conversations = {
            'annotations': [],
            'validations': [],
            'formatting': '',
            'scoring': ''
        }
        for agent_name, content in conversation_entries:
            if 'Annotation' in agent_name:
                cluster_conversations['annotations'].append(content)
            elif 'Validator' in agent_name:
                cluster_conversations['validations'].append(content)
            elif 'Formatting' in agent_name:
                cluster_conversations['formatting'] = content
            elif 'Scoring' in agent_name:
                cluster_conversations['scoring'] = content
        conversation_history_json[true_cell_type] = cluster_conversations

        # Data for HTML report (uses structured conversation history)
        html_row = {
            'Cluster ID': true_cell_type,
            'Predicted General Cell Type': main_cell_type,
            'Predicted Detailed Cell Type': sub_cell_types,
            'Possible Mixed Cell Types': possible_mixed_cell_types,
            'Marker Number': marker_number,
            'Marker List': marker_list,
            'Iterations': iterations,
            'Model': model,
            'Provider': provider,
            'Tissue': tissue,
            'Species': species,
            'Additional Info': additional_info or "N/A",
            'Conversation History': cluster_conversations  # Structured dict
        }
        if use_reference:
            html_row['Reference Used'] = ref_used
            html_row['Reference Preliminary Cell Type'] = ref_preliminary
            html_row['Reference Files'] = ref_files
        full_data_for_html.append(html_row)

        # Build summary data row
        summary_row = [
            true_cell_type,
            main_cell_type,
            sub_cell_types,
            possible_mixed_cell_types,
            marker_number,
            marker_list,
            iterations,
            model,
            provider,
            tissue,
            species
        ]
        if use_reference:
            summary_row.append(ref_used)
        summary_data.append(summary_row)

    # Generate output filenames based on input JSON filename
    base_name = os.path.splitext(output_name)[0]
    summary_csv_name = f"{base_name}_summary.csv"
    conversations_json_name = f"{base_name}_conversations.json"
    html_report_name = f"{base_name}_report.html"

    # Make sure the output directory exists
    output_dir = os.path.dirname(summary_csv_name)
    if output_dir and not os.path.exists(output_dir):
        os.makedirs(output_dir, exist_ok=True)

    # Sort the data by Cluster ID with natural/numeric ordering
    # This ensures "cluster 1", "cluster 2", "cluster 10" (not "cluster 1", "cluster 10", "cluster 2")
    summary_data.sort(key=lambda x: natural_sort_key(x[0]))  # Sort by first column (Cluster ID) numerically

    # Build headers for summary CSV (with optional reference columns)
    summary_headers = ['Cluster ID', 'Predicted General Cell Type', 'Predicted Detailed Cell Type',
                       'Possible Mixed Cell Types', 'Marker Number', 'Marker List', 'Iterations', 'Model', 'Provider',
                       'Tissue', 'Species']
    if use_reference:
        summary_headers.append('Reference Used')

    # Write the summary data CSV
    write_csv(summary_csv_name, summary_headers, summary_data)

    # Write the conversation history JSON file
    # Sort by cluster ID for consistent ordering
    sorted_conversations = {k: conversation_history_json[k] for k in sorted(conversation_history_json.keys(), key=natural_sort_key)}
    with open(conversations_json_name, 'w', encoding='utf-8') as f:
        json.dump(sorted_conversations, f, indent=2, ensure_ascii=False)

    # Generate HTML report with raw conversation history (preserving newlines)
    try:
        # Try relative import first (when used as package), fall back to absolute
        try:
            from CASSIA.reports.generate_batch_report import generate_batch_html_report_from_data
        except ImportError:
            try:
                from ..reports.generate_batch_report import generate_batch_html_report_from_data
            except ImportError:
                from generate_batch_report import generate_batch_html_report_from_data
        # Sort the HTML data the same way as CSV
        full_data_for_html.sort(key=lambda x: natural_sort_key(x['Cluster ID']))
        generate_batch_html_report_from_data(full_data_for_html, html_report_name)
        print(f"Three files have been created:")
        print(f"1. {summary_csv_name} (summary CSV)")
        print(f"2. {conversations_json_name} (conversation history JSON)")
        print(f"3. {html_report_name} (interactive HTML report)")
    except Exception as e:
        print(f"Warning: Could not generate HTML report: {e}")
        print(f"Two files have been created:")
        print(f"1. {summary_csv_name} (summary CSV)")
        print(f"2. {conversations_json_name} (conversation history JSON)")

    # Post-run reminder for free API users
    if _using_free_api:
        try:
            from CASSIA.core.free_api import get_remaining_free_clusters, MAX_FREE_CLUSTERS
            remaining_after = get_remaining_free_clusters()
            print(
                f"\n{'-'*60}\n"
                f"Free tier: {remaining_after} of {MAX_FREE_CLUSTERS} free cluster "
                f"annotations remaining.\n"
                f"To annotate more clusters, set your own API key:\n"
                f"  CASSIA.set_api_key('{provider}', 'your-key')\n"
                f"{'-'*60}"
            )
        except Exception:
            pass


def runCASSIA_batch_with_reference(*args, **kwargs):
    """
    DEPRECATED: Use runCASSIA_batch(use_reference=True) instead.

    This function is kept for backward compatibility and will be removed in a future version.
    """
    import warnings
    warnings.warn(
        "runCASSIA_batch_with_reference is deprecated. Use runCASSIA_batch(use_reference=True) instead.",
        DeprecationWarning,
        stacklevel=2
    )
    # Set use_reference=True (original default behavior when this function was called)
    kwargs.setdefault('use_reference', True)
    return runCASSIA_batch(*args, **kwargs)


# =============================================================================
# RE-EXPORTS FOR BACKWARD COMPATIBILITY
# =============================================================================
# The functions below have been moved to separate modules but are re-exported
# here to maintain backward compatibility with existing code that imports from
# tools_function.py (including R package via reticulate).

# From annotation_boost.py
try:
    from CASSIA.agents.annotation_boost.annotation_boost import runCASSIA_annotationboost, runCASSIA_annotationboost_additional_task
except ImportError:
    try:
        from ..agents.annotation_boost.annotation_boost import runCASSIA_annotationboost, runCASSIA_annotationboost_additional_task
    except ImportError:
        from annotation_boost import runCASSIA_annotationboost, runCASSIA_annotationboost_additional_task

# From generate_reports.py (HTML report generation)
try:
    from CASSIA.reports.generate_reports import (
        generate_analysis_html_report as generate_html_report,  # Renamed for backward compat
        process_single_report,
        generate_score_index_page as generate_index_page,  # Renamed for backward compat
        runCASSIA_generate_score_report
    )
except ImportError:
    try:
        from ..reports.generate_reports import (
            generate_analysis_html_report as generate_html_report,
            process_single_report,
            generate_score_index_page as generate_index_page,
            runCASSIA_generate_score_report
        )
    except ImportError:
        from generate_reports import (
            generate_analysis_html_report as generate_html_report,
            process_single_report,
            generate_score_index_page as generate_index_page,
            runCASSIA_generate_score_report
        )

# From pipeline.py (main pipeline)
try:
    from CASSIA.pipeline.pipeline import runCASSIA_pipeline
except ImportError:
    try:
        from ..pipeline.pipeline import runCASSIA_pipeline
    except ImportError:
        from pipeline import runCASSIA_pipeline

# From marker_utils.py (marker loading utilities)
try:
    from CASSIA.core.marker_utils import loadmarker, list_available_markers
except ImportError:
    try:
        from ..core.marker_utils import loadmarker, list_available_markers
    except ImportError:
        from marker_utils import loadmarker, list_available_markers

# From scoring.py (scoring functions)
try:
    from CASSIA.evaluation.scoring import (
        prompt_creator_score,
        extract_score_and_reasoning,
        score_single_analysis,
        process_single_row,
        runCASSIA_score_batch,
        score_annotation_batch
    )
except ImportError:
    try:
        from ..evaluation.scoring import (
            prompt_creator_score,
            extract_score_and_reasoning,
            score_single_analysis,
            process_single_row,
            runCASSIA_score_batch,
            score_annotation_batch
        )
    except ImportError:
        from scoring import (
            prompt_creator_score,
            extract_score_and_reasoning,
            score_single_analysis,
            process_single_row,
            runCASSIA_score_batch,
            score_annotation_batch
        )

# From Uncertainty_quantification.py (required by R package for uncertainty functions)
try:
    from CASSIA.agents.uncertainty.Uncertainty_quantification import (
        runCASSIA_n_times,
        runCASSIA_batch_n_times,
        runCASSIA_similarity_score_batch,
        runCASSIA_n_times_similarity_score
    )
except ImportError:
    try:
        from ..agents.uncertainty.Uncertainty_quantification import (
            runCASSIA_n_times,
            runCASSIA_batch_n_times,
            runCASSIA_similarity_score_batch,
            runCASSIA_n_times_similarity_score
        )
    except ImportError:
        try:
            from Uncertainty_quantification import (
                runCASSIA_n_times,
                runCASSIA_batch_n_times,
                runCASSIA_similarity_score_batch,
                runCASSIA_n_times_similarity_score
            )
        except ImportError:
            # Uncertainty_quantification module may not be available in all deployments
            pass

# End of tools_function.py
