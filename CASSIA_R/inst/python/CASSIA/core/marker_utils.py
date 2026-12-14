"""
Marker processing utilities for CASSIA.

This module provides functions for loading, parsing, and processing
marker gene data from various formats (Seurat, Scanpy).
"""

import re
import os
import pandas as pd
import numpy as np
from importlib import resources


def split_markers(marker_string):
    """
    Split a marker string into individual marker names.

    Handles various separator formats: comma+space, comma only, or space.

    Args:
        marker_string (str): String containing marker names

    Returns:
        list: List of individual marker names
    """
    # First, try splitting by comma and space
    markers = re.split(r',\s*', marker_string)

    # If that results in only one marker, try splitting by comma only
    if len(markers) == 1:
        markers = marker_string.split(',')

    # If still only one marker, try splitting by space
    if len(markers) == 1:
        markers = marker_string.split()

    # Remove any empty strings
    markers = [m.strip() for m in markers if m.strip()]

    return markers


VALID_RANKING_METHODS = [
    "avg_log2FC",
    "p_val_adj",
    "pct_diff",
    "Score",
    "logfc_pval",
    "rank_product",
    "specificity",
    "auc",
]

# Default sort direction per method: False = higher is better.
DEFAULT_SORT_DIRECTIONS = {
    "avg_log2FC": False,
    "p_val_adj": True,
    "pct_diff": False,
    "Score": False,
    "logfc_pval": False,
    "rank_product": True,   # mean rank, lower is better
    "specificity": False,
    "auc": False,
}

DEFAULT_MARKER_FILTERS = {
    "max_p_val_adj": 0.05,
    "min_log2fc": 0.25,
    "min_pct": 0.1,
}

_AUC_COLUMN_CANDIDATES = ("auc", "AUC", "auroc", "AUROC")


def resolve_marker_filters(marker_filters=None):
    """
    Merge user marker filters with the defaults.

    Args:
        marker_filters (dict or None): Any of ``max_p_val_adj``, ``min_log2fc`` and
            ``min_pct``. A value of None switches that filter off. Pass ``False`` (or
            the string ``"none"``) to switch every filter off and rank all genes.

    Returns:
        dict: Complete filter settings.
    """
    if marker_filters is False or (isinstance(marker_filters, str) and marker_filters.lower() == "none"):
        return {key: None for key in DEFAULT_MARKER_FILTERS}

    resolved = dict(DEFAULT_MARKER_FILTERS)
    if marker_filters is None:
        return resolved
    if not isinstance(marker_filters, dict):
        raise ValueError(
            "marker_filters must be a dict such as "
            "{'max_p_val_adj': 0.05, 'min_log2fc': 0.25, 'min_pct': 0.1}, None, or False"
        )
    unknown = set(marker_filters) - set(DEFAULT_MARKER_FILTERS)
    if unknown:
        raise ValueError(
            f"Unknown marker_filters keys: {sorted(unknown)}. "
            f"Valid keys: {sorted(DEFAULT_MARKER_FILTERS)}"
        )
    for key, value in marker_filters.items():
        resolved[key] = None if value is None else float(value)
    return resolved


def _find_auc_column(df):
    for col in _AUC_COLUMN_CANDIDATES:
        if col in df.columns:
            return col
    return None


def _validate_ranking_parameters(df, ranking_method, ascending):
    """
    Validate ranking method and column existence.

    Args:
        df: DataFrame to validate
        ranking_method (str): Ranking method to use
        ascending: Sort direction

    Raises:
        ValueError: If ranking method is invalid or required column is missing
    """
    if ranking_method not in VALID_RANKING_METHODS:
        raise ValueError(f"ranking_method must be one of {VALID_RANKING_METHODS}")

    if ranking_method == "Score" and "Score" not in df.columns:
        available_cols = [col for col in df.columns if col.lower() in ['score', 'scores']]
        if available_cols:
            suggestion = f". Did you mean '{available_cols[0]}'?"
        else:
            suggestion = ". Available numeric columns: " + ", ".join(df.select_dtypes(include=[np.number]).columns.tolist())
        raise ValueError(f"Column 'Score' not found in DataFrame{suggestion}")

    if ranking_method in ("p_val_adj", "logfc_pval") and "p_val_adj" not in df.columns:
        raise ValueError(f"Column 'p_val_adj' required for {ranking_method} ranking")

    if ranking_method == "auc" and _find_auc_column(df) is None:
        raise ValueError(
            "auc ranking needs an AUC column (one of: "
            + ", ".join(_AUC_COLUMN_CANDIDATES)
            + "), e.g. from presto::wilcoxauc"
        )


def _prepare_ranking_column(df, ranking_method):
    """
    Prepare the ranking column, calculating it when the method is derived.

    Derived methods:
        pct_diff      pct.1 - pct.2
        logfc_pval    avg_log2FC * -log10(p_val_adj)
        rank_product  mean of the per-cluster ranks of avg_log2FC, p_val_adj and pct_diff
        specificity   avg_log2FC * log(1 + n_clusters / n_clusters_where_gene_passes)
        auc           the AUC column from the input

    Args:
        df: Filtered long-format DataFrame (cluster, gene, statistics)
        ranking_method (str): Ranking method to use

    Returns:
        tuple: (prepared DataFrame, column name to sort by)
    """
    df_copy = df.copy()

    if ranking_method == "pct_diff":
        if "pct.1" not in df_copy.columns or "pct.2" not in df_copy.columns:
            raise ValueError("Columns 'pct.1' and 'pct.2' required for pct_diff ranking")
        df_copy["pct_diff"] = df_copy["pct.1"] - df_copy["pct.2"]
        return df_copy, "pct_diff"

    if ranking_method == "logfc_pval":
        pvals = pd.to_numeric(df_copy["p_val_adj"], errors="coerce").clip(lower=1e-300)
        df_copy["logfc_pval"] = df_copy["avg_log2FC"] * -np.log10(pvals)
        return df_copy, "logfc_pval"

    if ranking_method == "rank_product":
        group = df_copy.groupby("cluster", observed=True)
        rank_cols = [group["avg_log2FC"].rank(ascending=False, method="average")]
        if "p_val_adj" in df_copy.columns:
            rank_cols.append(group["p_val_adj"].rank(ascending=True, method="average"))
        if "pct.1" in df_copy.columns and "pct.2" in df_copy.columns:
            df_copy["_pct_diff"] = df_copy["pct.1"] - df_copy["pct.2"]
            rank_cols.append(
                df_copy.groupby("cluster", observed=True)["_pct_diff"].rank(ascending=False, method="average")
            )
        df_copy["rank_product"] = pd.concat(rank_cols, axis=1).mean(axis=1)
        return df_copy, "rank_product"

    if ranking_method == "specificity":
        n_clusters = max(df_copy["cluster"].nunique(), 1)
        clusters_per_gene = df_copy.groupby("gene", observed=True)["cluster"].transform("nunique")
        df_copy["specificity"] = df_copy["avg_log2FC"] * np.log1p(n_clusters / clusters_per_gene)
        return df_copy, "specificity"

    if ranking_method == "auc":
        return df_copy, _find_auc_column(df_copy)

    return df_copy, ranking_method


def _get_sort_direction(ranking_method, ascending):
    """
    Get the sort direction for the ranking method.

    Args:
        ranking_method (str): Ranking method being used
        ascending: User-specified sort direction, or None for default

    Returns:
        bool: True for ascending, False for descending
    """
    if ascending is not None:
        return ascending
    return DEFAULT_SORT_DIRECTIONS.get(ranking_method, False)


def _apply_marker_filters(df, filters, pct_rule="pct1"):
    """Keep significant, upregulated, expressed genes according to ``filters``."""
    mask = pd.Series(True, index=df.index)
    if filters["max_p_val_adj"] is not None and "p_val_adj" in df.columns:
        mask &= pd.to_numeric(df["p_val_adj"], errors="coerce") < filters["max_p_val_adj"]
    if filters["min_log2fc"] is not None:
        mask &= df["avg_log2FC"] > filters["min_log2fc"]
    if filters["min_pct"] is not None and "pct.1" in df.columns:
        if pct_rule == "either" and "pct.2" in df.columns:
            mask &= (df["pct.1"] >= filters["min_pct"]) | (df["pct.2"] >= filters["min_pct"])
        else:
            mask &= df["pct.1"] >= filters["min_pct"]
    return df[mask].copy()


def _rank_and_collapse(df_filtered, n_genes, ranking_method, ascending, warn_nan=False):
    """Rank genes inside each cluster and collapse the top n into a marker string."""
    if df_filtered.empty:
        return pd.DataFrame(columns=['cluster', 'markers'])

    _validate_ranking_parameters(df_filtered, ranking_method, ascending)
    df_prepared, sort_column = _prepare_ranking_column(df_filtered, ranking_method)
    sort_ascending = _get_sort_direction(ranking_method, ascending)

    # Break ties with a second statistic instead of arbitrary order. This matters
    # for p_val_adj, where many genes underflow to exactly 0.
    sort_by, sort_dirs = [sort_column], [sort_ascending]
    if sort_column != "avg_log2FC":
        sort_by.append("avg_log2FC")
        sort_dirs.append(False)
    elif "p_val_adj" in df_prepared.columns:
        sort_by.append("p_val_adj")
        sort_dirs.append(True)

    top_markers = []
    for cluster in df_prepared['cluster'].unique():
        cluster_data = df_prepared[df_prepared['cluster'] == cluster]
        if warn_nan:
            nan_count = cluster_data[sort_column].isna().sum()
            if nan_count > 0:
                print(f"Warning: {nan_count} NaN values found in {sort_column} column for cluster {cluster}, they will be placed at the end")
        top_markers.append(
            cluster_data
            .sort_values(sort_by, ascending=sort_dirs, na_position='last', kind='mergesort')
            .head(n_genes)
        )

    top_markers = pd.concat(top_markers, ignore_index=True)
    return (top_markers
            .groupby('cluster', observed=True)
            .agg({'gene': lambda x: ','.join(x.astype(str))})
            .rename(columns={'gene': 'markers'})
            .reset_index())


def _replace_infinite_logfc(series):
    series = pd.to_numeric(series.replace({'inf': np.inf, '-inf': -np.inf}), errors='coerce')
    finite = series.replace([np.inf, -np.inf], np.nan)
    return series.replace([np.inf, -np.inf], [finite.max(), finite.min()])


def get_top_markers(df, n_genes=10, format_type=None, ranking_method="avg_log2FC", ascending=None,
                    marker_filters=None):
    """
    Get top markers from either Seurat or Scanpy differential expression results.

    Args:
        df: Either a pandas DataFrame (Seurat format, or Scanpy flat DataFrame from
            sc.get.rank_genes_groups_df), or dictionary (Scanpy structured array format)
        n_genes: Number of top genes to return per cluster
        format_type: Either 'seurat', 'scanpy', 'scanpy_df', or None (auto-detect)
        ranking_method: Method to rank genes:
            'avg_log2FC'   - log2 fold change (default)
            'p_val_adj'    - adjusted p-value, smallest first
            'pct_diff'     - pct.1 - pct.2
            'Score'        - a user-supplied 'Score' column
            'logfc_pval'   - avg_log2FC * -log10(p_val_adj), effect size and significance together
            'rank_product' - mean rank across avg_log2FC, p_val_adj and pct_diff
            'specificity'  - avg_log2FC down-weighted for genes that are markers of many clusters
            'auc'          - an AUC column (e.g. from presto::wilcoxauc)
        ascending: Sort direction (None uses default for each method)
        marker_filters: Dict overriding the filters applied before ranking, with keys
            'max_p_val_adj' (default 0.05), 'min_log2fc' (default 0.25) and
            'min_pct' (default 0.1). Set a key to None to switch that filter off,
            or pass False to switch every filter off.

    Returns:
        pandas DataFrame with cluster and marker columns
    """
    filters = resolve_marker_filters(marker_filters)

    # Auto-detect format if not specified
    if format_type is None:
        if isinstance(df, pd.DataFrame):
            # Check for scanpy flat DataFrame format from sc.get.rank_genes_groups_df()
            # Has columns: group, names, scores, logfoldchanges, pvals, pvals_adj
            if 'group' in df.columns and 'names' in df.columns and 'logfoldchanges' in df.columns:
                format_type = 'scanpy_df'
            # Check for Seurat format (has cluster and gene columns)
            elif 'cluster' in df.columns and 'gene' in df.columns:
                format_type = 'seurat'
            # Fallback: try scanpy structured array format
            elif 'names' in df and hasattr(df['names'], 'dtype') and hasattr(df['names'].dtype, 'names') and df['names'].dtype.names is not None:
                format_type = 'scanpy'
            else:
                # Default to seurat if it looks like a DataFrame
                format_type = 'seurat'
        elif hasattr(df, '__getitem__') and 'names' in df:
            # Dictionary-like structure (scanpy structured array)
            format_type = 'scanpy'
        else:
            format_type = 'seurat'

    if format_type == 'scanpy_df':
        # Scanpy flat DataFrame from sc.get.rank_genes_groups_df()
        print("Detected scanpy DataFrame format (from sc.get.rank_genes_groups_df)")
        df_work = df.copy().rename(columns={
            'group': 'cluster',
            'names': 'gene',
            'logfoldchanges': 'avg_log2FC',
            'pvals_adj': 'p_val_adj'
        })
        df_work['avg_log2FC'] = _replace_infinite_logfc(df_work['avg_log2FC'])

        # PCT columns come from enhance_scanpy_markers (pct.1/pct.2)
        has_pct = 'pct.1' in df.columns
        if has_pct and 'pct.2' not in df_work.columns:
            df_work['pct.2'] = 0

        df_filtered = _apply_marker_filters(df_work, filters, pct_rule="pct1")

        # Keep the scanpy score available as 'Score'
        if 'scores' in df_filtered.columns and 'Score' not in df_filtered.columns:
            df_filtered['Score'] = df_filtered['scores']

        if ranking_method in ("pct_diff",) and not has_pct:
            print("Warning: pct_diff ranking requires PCT columns. Falling back to avg_log2FC.")
            ranking_method = "avg_log2FC"

        return _rank_and_collapse(df_filtered, n_genes, ranking_method, ascending)

    elif format_type == 'scanpy':
        # Scanpy structured array format (adata.uns['rank_genes_groups'])
        clusters = df['names'].dtype.names
        frames = []
        for cluster in clusters:
            logfc = df['logfoldchanges'][cluster].astype(float).copy()

            # Replace inf/-inf and NaN with max/min finite values
            finite_mask = np.isfinite(logfc)
            if finite_mask.any():
                max_finite = logfc[finite_mask].max()
                min_finite = logfc[finite_mask].min()
                logfc = np.where(np.isnan(logfc), max_finite, logfc)
                logfc = np.where(np.isposinf(logfc), max_finite, logfc)
                logfc = np.where(np.isneginf(logfc), min_finite, logfc)
            else:
                logfc = np.ones_like(logfc) * 1.0

            pcts = df['pcts'][cluster].astype(float).copy()
            cluster_df = pd.DataFrame({
                'cluster': cluster,
                'gene': df['names'][cluster],
                'avg_log2FC': logfc,
                'p_val_adj': df['pvals_adj'][cluster].astype(float).copy(),
                'pct.1': pcts,
                'pct.2': np.zeros_like(pcts),
            })
            if 'scores' in df:
                cluster_df['Score'] = df['scores'][cluster].astype(float)
            frames.append(cluster_df)

        if not frames:
            return pd.DataFrame(columns=['cluster', 'markers'])
        df_filtered = _apply_marker_filters(pd.concat(frames, ignore_index=True), filters, pct_rule="pct1")
        return _rank_and_collapse(df_filtered, n_genes, ranking_method, ascending)

    else:  # Seurat format
        df = df.copy()
        df['avg_log2FC'] = _replace_infinite_logfc(df['avg_log2FC'])
        df_filtered = _apply_marker_filters(df, filters, pct_rule="either")
        return _rank_and_collapse(df_filtered, n_genes, ranking_method, ascending, warn_nan=True)


# ---------------------------------------------------------------------------
# Layered (hierarchical) marker tables
# ---------------------------------------------------------------------------

# Column name -> description shown to the LLM. Order is the order the layers are
# presented in: lineage evidence first, then subtype evidence, then final-label.
LAYERED_MARKER_COLUMNS = {
    "target_vs_background_markers": (
        "Lineage markers (this subcluster vs cells outside its parent population, "
        "sibling subclusters excluded)"
    ),
    "local_markers": (
        "Subtype markers (this subcluster vs its sibling subclusters inside the parent population)"
    ),
    "global_relabel_markers": (
        "Global markers (this subcluster vs all other cells in the dataset)"
    ),
}

# Short names accepted by the ``marker_layers`` argument.
MARKER_LAYER_ALIASES = {
    "target_vs_background": "target_vs_background_markers",
    "background": "target_vs_background_markers",
    "lineage": "target_vs_background_markers",
    "local": "local_markers",
    "within": "local_markers",
    "subtype": "local_markers",
    "global_relabel": "global_relabel_markers",
    "global": "global_relabel_markers",
}


def is_layered_marker_table(df):
    """True if ``df`` holds per-layer marker columns (from compute_*_marker_sets)."""
    return isinstance(df, pd.DataFrame) and any(col in df.columns for col in LAYERED_MARKER_COLUMNS)


def _resolve_marker_layers(df, marker_layers=None):
    if marker_layers is None:
        return [col for col in LAYERED_MARKER_COLUMNS if col in df.columns]
    if isinstance(marker_layers, str):
        marker_layers = [marker_layers]
    resolved = []
    for layer in marker_layers:
        col = MARKER_LAYER_ALIASES.get(layer, layer)
        if col not in LAYERED_MARKER_COLUMNS:
            raise ValueError(
                f"Unknown marker layer '{layer}'. Use one of: "
                + ", ".join(sorted(set(MARKER_LAYER_ALIASES) | set(LAYERED_MARKER_COLUMNS)))
            )
        if col not in df.columns:
            raise ValueError(f"Marker layer '{layer}' requested, but column '{col}' is not in the marker table")
        if col not in resolved:
            resolved.append(col)
    return resolved


def _layer_gene_lists(row, marker_layers, n_genes=None):
    """Per-layer gene lists for one row, skipping empty layers and layers whose
    list repeats an earlier one (e.g. lineage == global for an only child)."""
    out, seen_lists = [], set()
    for col in marker_layers:
        value = row.get(col)
        if value is None or (isinstance(value, float) and np.isnan(value)) or not str(value).strip():
            continue
        genes = split_markers(str(value))
        if n_genes:
            genes = genes[:n_genes]
        if not genes:
            continue
        signature = tuple(g.upper() for g in genes)
        if signature in seen_lists:
            continue
        seen_lists.add(signature)
        out.append((col, genes))
    return out


def layered_marker_inputs(row, marker_layers, n_genes=None, include_parent_name=False):
    """
    Turn one row of a layered marker table into annotation inputs.

    Args:
        row: A row (Series) of a layered marker table.
        marker_layers: Resolved layer column names, in presentation order.
        n_genes: Optional cap on genes per layer.
        include_parent_name: Name the parent population in the context text
            (only for subclusters with siblings). Off by default: in benchmarks the
            layered gene lists carried the gain, a correct parent name added little,
            and an imprecise one pulled subclusters toward the wrong type.

    Returns:
        tuple: (merged ordered marker list without duplicates, labeled context text)
    """
    lists = _layer_gene_lists(row, marker_layers, n_genes)
    merged, seen = [], set()
    for _, genes in lists:
        for gene in genes:
            key = gene.upper()
            if key not in seen:
                seen.add(key)
                merged.append(gene)

    # A single list carries no extra structure; the merged list says it all.
    if len(lists) < 2:
        return merged, ""

    cols = [col for col, _ in lists]
    has_local = "local_markers" in cols
    header = "Markers for this cluster were computed in several comparisons"
    parent = row.get("parent")
    # Name the parent only for a real subcluster (one with siblings). For an only
    # child the parent is the same cells, and the name adds nothing but a hint
    # the model may over-trust.
    if (include_parent_name and has_local and parent is not None
            and str(parent).strip() and str(parent).lower() != "nan"):
        header += f"; it is one of several subclusters of the '{parent}' population"
    guidance = []
    if "target_vs_background_markers" in cols:
        guidance.append("use the lineage markers to confirm the broad cell type")
    if has_local:
        guidance.append("use the subtype markers to decide the subtype")
    text = header + ":\n" + "\n".join(
        f"- {LAYERED_MARKER_COLUMNS[col]}: {', '.join(genes)}" for col, genes in lists
    )
    if guidance:
        text += "\n" + " and ".join(guidance).capitalize() + "."
    text += " The ranked marker list above merges these lists."
    return merged, text


def layered_to_cluster_marker_table(df, marker_layers=None, n_genes=None):
    """
    Collapse a layered marker table into the two-column (cluster, markers) form.

    The markers cell holds the labeled per-layer lists separated by ``;`` so that
    prompts built from a single marker string still see which list is which.
    """
    layers = _resolve_marker_layers(df, marker_layers)
    cluster_col = "cluster" if "cluster" in df.columns else df.columns[0]
    rows = []
    for _, row in df.iterrows():
        parts = [
            f"{LAYERED_MARKER_COLUMNS[col].split(' (')[0]}: {', '.join(genes)}"
            for col, genes in _layer_gene_lists(row, layers, n_genes)
        ]
        rows.append({"cluster": row[cluster_col], "markers": "; ".join(parts)})
    return pd.DataFrame(rows, columns=["cluster", "markers"])


def prepare_marker_table(df, n_genes=50, ranking_method="avg_log2FC", ascending=None,
                         marker_filters=None, marker_layers=None):
    """
    Return a two-column (cluster, markers) table from any supported marker input.

    Handles layered marker tables, already-collapsed two-column tables, and raw
    Seurat/Scanpy differential expression tables (via get_top_markers).
    """
    if is_layered_marker_table(df):
        return layered_to_cluster_marker_table(df, marker_layers=marker_layers, n_genes=n_genes)
    if isinstance(df, pd.DataFrame) and len(df.columns) == 2:
        return df.copy()
    return get_top_markers(df, n_genes=n_genes, ranking_method=ranking_method,
                           ascending=ascending, marker_filters=marker_filters)


def loadmarker(marker_type="processed"):
    """
    Load built-in marker files.

    Args:
        marker_type (str): Type of markers to load. Options:
            - "processed": For processed marker data
            - "unprocessed": For raw unprocessed marker data
            - "subcluster_results": For subcluster analysis results

    Returns:
        pandas.DataFrame: Marker data

    Raises:
        ValueError: If marker_type is not recognized
    """
    marker_files = {
        "processed": "processed.csv",
        "unprocessed": "unprocessed.csv",
        "subcluster_results": "subcluster_results.csv"
    }

    if marker_type not in marker_files:
        raise ValueError(f"Unknown marker type: {marker_type}. Available types: {list(marker_files.keys())}")

    filename = marker_files[marker_type]

    try:
        # Using importlib.resources for Python 3.7+
        with resources.path('CASSIA.data', filename) as file_path:
            # Use index_col=0 to treat the first column as index (not data)
            # This handles CSV files that were saved with row indices
            df = pd.read_csv(file_path)
            # Drop any unnamed index columns that pandas creates
            unnamed_cols = [col for col in df.columns if col.startswith('Unnamed:')]
            if unnamed_cols:
                df = df.drop(columns=unnamed_cols)
            return df
    except Exception as e:
        raise Exception(f"Error loading marker file: {str(e)}")


def list_available_markers():
    """
    List all available built-in marker sets.

    Returns:
        list: Names of available marker sets (without .csv extension)
    """
    try:
        with resources.path('CASSIA.data', '') as data_path:
            marker_files = [f for f in os.listdir(data_path) if f.endswith('.csv')]
        return [f.replace('.csv', '') for f in marker_files]
    except Exception as e:
        raise Exception(f"Error listing marker files: {str(e)}")
