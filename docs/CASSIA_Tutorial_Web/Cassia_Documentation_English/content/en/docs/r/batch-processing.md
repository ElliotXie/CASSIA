---
title: Batch Processing
---

## Overview

Batch processing allows you to annotate all clusters in your single-cell dataset in one run. CASSIA processes multiple clusters in parallel, generating cell type predictions with detailed reasoning for each cluster.

---

## Quick Start

```R
runCASSIA_batch(
    marker = markers,
    output_name = "my_annotation",
    model = "anthropic/claude-sonnet-5.6",
    tissue = "brain",
    species = "human",
    provider = "openrouter"
)
```

---

## Input

### Marker Data Formats

CASSIA accepts three input formats:

**1. Seurat FindAllMarkers Output (Recommended)**

Standard output from Seurat's `FindAllMarkers` function with differential expression statistics:

| p_val | avg_log2FC | pct.1 | pct.2 | p_val_adj | cluster | gene |
|-------|------------|-------|-------|-----------|---------|------|
| 0 | 3.02 | 0.973 | 0.152 | 0 | 0 | CD79A |
| 0 | 2.74 | 0.938 | 0.125 | 0 | 0 | MS4A1 |
| 0 | 2.54 | 0.935 | 0.138 | 0 | 0 | CD79B |
| 0 | 1.89 | 0.812 | 0.089 | 0 | 1 | IL7R |
| 0 | 1.76 | 0.756 | 0.112 | 0 | 1 | CCR7 |

**2. Scanpy rank_genes_groups Output**

Output from Scanpy's `sc.tl.rank_genes_groups()` function, typically exported using `sc.get.rank_genes_groups_df()`:

| group | names | scores | pvals | pvals_adj | logfoldchanges |
|-------|-------|--------|-------|-----------|----------------|
| 0 | CD79A | 28.53 | 0 | 0 | 3.02 |
| 0 | MS4A1 | 25.41 | 0 | 0 | 2.74 |
| 0 | CD79B | 24.89 | 0 | 0 | 2.54 |
| 1 | IL7R | 22.15 | 0 | 0 | 1.89 |
| 1 | CCR7 | 20.87 | 0 | 0 | 1.76 |

**3. Simplified Format**

A two-column data frame with cluster ID and comma-separated marker genes:

| cluster | marker_genes |
|---------|--------------|
| 0 | CD79A,MS4A1,CD79B,HLA-DRA,TCL1A |
| 1 | IL7R,CCR7,LEF1,TCF7,FHIT,MAL |
| 2 | CD8A,CD8B,GZMK,CCL5,NKG7 |

### Loading Marker Data

```R
# Option 1: Use Seurat's FindAllMarkers output directly (Recommended)
# (assuming you already have a Seurat object)
markers <- FindAllMarkers(seurat_obj)

# Option 2: Load Scanpy rank_genes_groups output (exported as CSV)
markers <- read.csv("scanpy_markers.csv")

# Option 3: Load your own simplified marker data
markers <- read.csv("path/to/your/markers.csv")

# Load example marker data for testing
markers <- loadExampleMarkers()

# Preview the data
head(markers)
```

---

## Parameters

### Required

| Parameter | Description |
|-----------|-------------|
| `marker` | Marker data (data frame or file path) |
| `output_name` | Base name for output files |
| `model` | LLM model ID (see Model Selection below) |
| `tissue` | Tissue type (e.g., `"brain"`, `"blood"`) |
| `species` | Species (e.g., `"human"`, `"mouse"`) |
| `provider` | API provider (`"openrouter"`, `"openai"`, `"anthropic"`) or custom base URL |

### Optional

| Parameter | Default | Description |
|-----------|---------|-------------|
| `max_workers` | 10 | Number of parallel workers. Recommend ~75% of CPU cores. |
| `n_genes` | 50 | Top marker genes per cluster |
| `additional_info` | `NULL` | Extra experimental context (see below) |
| `temperature` | 0 | Output randomness (0=deterministic, 1=creative). Keep at 0 for reproducible results. |
| `validator_involvement` | `"v1"` | Validation intensity: `"v1"` (moderate) or `"v0"` (high, slower) |
| `reasoning` | `NULL` | Reasoning depth for models that support it, such as the GPT-6 series: `"low"`, `"medium"`, `"high"` |
| `ranking_method` | `"avg_log2FC"` | Gene ranking: `"avg_log2FC"`, `"p_val_adj"`, `"pct_diff"`, `"Score"`, `"logfc_pval"`, `"rank_product"`, `"specificity"`, `"auc"` (see below) |
| `ascending` | `NULL` | Sort direction (uses method default) |
| `marker_filters` | `NULL` | Filters applied before ranking (see below) |
| `marker_layers` | `NULL` | Layers to use from a layered marker table (see [Subclustering](subclustering-analysis.md#layered-marker-sets-for-subclusters)) |
| `include_parent_name` | `FALSE` | Also name each subcluster's parent in the prompt (layered tables only; use only with trusted, broad parent labels) |
| `celltype_column` | `NULL` | Column name for cluster IDs |
| `gene_column_name` | `NULL` | Column name for gene symbols |
| `max_retries` | 1 | Max retries for failed API calls |
| `validate_api_key_before_start` | `TRUE` | Test the API key with one small call before starting (skipped for custom base URLs) |

### Parameter Details

**Model Selection**
- Default on OpenRouter is `openai/gpt-6.1-terra`; `anthropic/claude-sonnet-5.6` is a high-performance alternative
- Use `google/gemini-helium` for faster, preliminary analysis
- For detailed model recommendations, see [How to Select Models and Providers](setting-up-cassia.md#how-to-select-models-and-providers)

**Marker Gene Selection**
- Default: top 50 genes per cluster
- `ranking_method` controls how marker genes are ranked and selected:
  - `"avg_log2FC"` (default): Rank by average log2 fold change
  - `"p_val_adj"`: Rank by adjusted p-value (ties, e.g. many genes with p = 0, are broken by log2 fold change)
  - `"pct_diff"`: Rank by difference in percentage expression (`pct.1 - pct.2`)
  - `"Score"`: Rank by a custom `Score` column
  - `"logfc_pval"`: Rank by `avg_log2FC × -log10(p_val_adj)`, combining effect size and significance
  - `"rank_product"`: Rank by the mean of each gene's ranks for log2 fold change, adjusted p-value and `pct_diff`; more robust than any single statistic
  - `"specificity"`: log2 fold change down-weighted for genes that are markers of many clusters, which pushes housekeeping-like genes (ribosomal, stress) down the list
  - `"auc"`: Rank by an AUC column (`auc`/`AUC`), e.g. from `presto::wilcoxauc`
- Default filters before ranking: adjusted p-value < 0.05, avg_log2FC > 0.25, min percentage ≥ 0.1
- Change them with `marker_filters`, e.g. `marker_filters = list(max_p_val_adj = 0.01, min_pct = NA)`. Set one to `NA` to switch it off, or pass `FALSE` to rank every gene with no filtering (for example, a plain sort by p-value)
- If fewer than 50 genes pass filters, all passing genes are used

**Additional Context**
- Use `additional_info` to provide experimental context
- Examples:
  - Treatment conditions: `"Samples were antibody-treated"`
  - Analysis focus: `"Please carefully distinguish between cancer and non-cancer cells"`
- Tip: Compare results with and without additional context

---

## Output

### Files Generated

| File | Description |
|------|-------------|
| `{output_name}_summary.csv` | Annotation results with cell types, markers, and metadata |
| `{output_name}_conversations.json` | Complete conversation history for debugging |
| `{output_name}_report.html` | Interactive HTML report with visualizations |

### Add Results to Seurat Object

You can easily add the annotation results back to your Seurat object using `add_cassia_to_seurat`. This function maps the CASSIA results to your Seurat object based on cluster identifiers.

```R
seurat_obj <- add_cassia_to_seurat(
    seurat_obj = seurat_obj,
    cassia_results_path = "my_annotation_summary.csv",
    cluster_col = "seurat_clusters",
    cassia_cluster_col = "Cluster ID",
    columns_to_include = 2  # 1 = merged groupings only (default), 2 = all metrics
)
```

This adds columns to your Seurat object:
- `CASSIA_general_celltype`: The broad cell type
- `CASSIA_sub_celltype`: The most likely specific cell type
- `CASSIA_sub_celltype_all`: The full list of specific cell types
- `CASSIA_sub_celltype_1`, `CASSIA_sub_celltype_2`, `CASSIA_sub_celltype_3`: The ranked specific cell types
- `CASSIA_mixed_celltype`: Information on potential mixed populations
- `CASSIA_combined_celltype`: The broad and most likely specific cell type, as "General :: Subtype"
- `CASSIA_score` and `CASSIA_merged_grouping_1/2/3`: Only if the CSV contains scores or merged groupings (e.g., `{name}_FINAL_RESULTS.csv` from [Fast Mode](fast-mode.md))
