---
title: Subclustering Analysis (Optional)
---

## Overview

Subclustering analysis is a powerful technique for studying specific cell populations in greater detail. This feature allows you to analyze subclustered populations, such as T cells or fibroblasts, using Cassia and Seurat.

## Quick Start

```r
runCASSIA_subclusters(
    marker = marker_sub,
    major_cluster_info = "cd8 t cell",
    output_name = "subclustering_results",
    model = "anthropic/claude-sonnet-5.6",
    provider = "openrouter",
    tissue = "lung",
    species = "human"
)
```

## Input

### Prerequisites
- A Seurat object containing your single-cell data
- The Cassia package installed and loaded
- Basic familiarity with R and single-cell analysis

### Workflow Summary
1. Initial Cassia analysis on full dataset
2. Subcluster extraction and processing
3. Marker identification for subclusters
4. Cassia subclustering analysis
5. Uncertainty assessment (optional)

### Preparing Subclusters

First, run the default Cassia pipeline on your complete dataset to identify major cell populations. Then extract and process your target cluster using Seurat:

```r
# Extract target population (example using CD8+ T cells)
cd8_cells <- subset(large, cell_ontology_class == "cd8-positive, alpha-beta t cell")

# Normalize data
cd8_cells <- NormalizeData(cd8_cells)

# Identify variable features
cd8_cells <- FindVariableFeatures(cd8_cells,
    selection.method = "vst",
    nfeatures = 2000)

# Scale data
all.genes <- rownames(cd8_cells)
cd8_cells <- ScaleData(cd8_cells, features = all.genes)

# Run PCA
cd8_cells <- RunPCA(cd8_cells,
    features = VariableFeatures(object = cd8_cells),
    npcs = 30)

# Perform clustering
cd8_cells <- FindNeighbors(cd8_cells, dims = 1:20)
cd8_cells <- FindClusters(cd8_cells, resolution = 0.3)

# Generate UMAP visualization
cd8_cells <- RunUMAP(cd8_cells, dims = 1:20)
```

### Marker Identification

Identify markers for each subcluster:

```r
# Find markers
cd8_markers <- FindAllMarkers(cd8_cells,
    only.pos = TRUE,
    min.pct = 0.1,
    logfc.threshold = 0.25)

# Filter significant markers
cd8_markers <- cd8_markers %>% filter(p_val_adj < 0.05)

# Save results
write.csv(cd8_markers, "cd8_subcluster_markers.csv")
```

### Layered Marker Sets for Subclusters

Markers computed only inside the parent population (subcluster vs its siblings) show what separates the subtypes, but they lose the shared lineage markers. If you subcluster neurons and compare neurons only with neurons, the neuron markers themselves disappear. CASSIA can compute three marker lists per subcluster and give all of them to the model:

| Layer | Comparison | What it shows |
|-------|------------|---------------|
| `target_vs_background` | subcluster vs cells **outside** the parent, sibling subclusters excluded | lineage identity ("this is a T cell") |
| `local` | subcluster vs its **sibling** subclusters inside the parent | subtype ("which T cell") |
| `global_relabel` | subcluster vs **all other** cells | final-label markers |

These functions work directly on a Seurat object (using `Seurat::FindMarkers`). They also accept an AnnData object or `.h5ad` path, in which case the Python/scanpy implementation is used. Put the subcluster labels back into the full object's metadata first.

For one parent population:

```r
sets <- compute_subcluster_marker_sets(
  seurat_obj,
  parent_col = "major_celltype",
  parent_label = "T cell",
  subcluster_col = "t_subcluster",
  n_genes = 50
)
runCASSIA_subclusters(
  marker = sets$combined_markers,
  major_cluster_info = "T cell",
  output_name = "t_subclusters_layered",
  model = "anthropic/claude-sonnet-5.6",
  provider = "openrouter"
)
```

For a whole hierarchy with any number of levels (broadest first), `compute_hierarchical_marker_sets` runs this for every parent node. Child labels only need to be unique within their parent:

```r
hier <- compute_hierarchical_marker_sets(
  seurat_obj,
  level_cols = c("major", "minor", "subtype"),   # e.g. Immune > T > CD8 Tem
  n_genes = 50,
  output_dir = "hierarchical_markers",
  max.cells.per.ident = 2000                      # passed to FindMarkers to speed up large objects
)
level2 <- hier$by_level[["2"]]                    # one row per level-2 node

runCASSIA_batch(
  marker = level2,
  output_name = "subtype_annotation",
  tissue = "colon",
  species = "human",
  marker_layers = c("target_vs_background", "local")   # optional; default uses every layer
)
```

When `runCASSIA_batch` receives a layered table, each subcluster gets a merged marker list plus a labeled breakdown of the layers in the prompt. Top-level clusters have no parent, so they only get a cluster-vs-rest list (`global_relabel_markers`). An only child (a parent with a single child) has no `local` list, and its lineage list equals its global list, so it is annotated from that one list.

By default the parent's name is **not** put in the prompt. On seven benchmark datasets the layered marker lists alone raised strict accuracy from 78% to 85% over flat markers; a correct parent name added about two more points, but a parent name taken from an earlier automatic annotation (often imprecise, e.g. calling a mixed lymphoid group "T cell") pulled subclusters toward it and erased most of the gain. Set `include_parent_name = TRUE` only when your parent labels are trusted, broad lineages ("T cell", "Myeloid"), never a subtype name. The CLI flag is `--include-parent-name`.

Genes are filtered (log2FC ≥ 0.25, adjusted p ≤ 0.05, detected in ≥ 10% of the target cells) and then ordered by `rank_by`: `"avg_log2FC"` (default), `"logfc_pval"`, `"p_val_adj"` or `"pct_diff"`. Change the filters with `min_log2fc`, `max_p_val_adj` and `min_pct` (`NULL` turns one off). For Seurat objects, extra arguments such as `assay` or `max.cells.per.ident` are passed to `FindMarkers`.

## Parameters

### Required Parameters

| Parameter | Description |
|-----------|-------------|
| `marker` | Marker genes for the subclusters (data frame or CSV file path) |
| `major_cluster_info` | Description of the parent cluster or context (e.g., "CD8+ T cells" or "cd8 t cell mixed with other celltypes") |
| `output_name` | Base name for the output CSV file |
| `model` | LLM model to use |
| `provider` | API provider |

### Optional Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `temperature` | 0 | Sampling temperature (0-1) |
| `n_genes` | 50 | Number of top marker genes to use |
| `tissue` | NULL | Tissue type being analyzed (e.g., "lung", "brain") |
| `species` | NULL | Species being analyzed (e.g., "human", "mouse") |
| `additional_context` | NULL | Extra context added to the prompt |
| `use_reference` | FALSE | Retrieve expert subtype references and inject them into the subclustering prompt |
| `reference_model` | NULL | Model used for reference selection (defaults to the provider's fast model) |
| `reference_provider` | NULL | Provider used for reference selection (defaults to `provider`) |
| `reference_cell_type_hint` | NULL | Parent lineage hint for reference selection (e.g., "macrophage") |
| `reference_depth` | "detailed" | How much of each reference is read: "detailed" or "summary" |

### Reference-Assisted Subclustering

Reference mode is useful for difficult subtype problems such as macrophage,
fibroblast, or immune-cell subclustering. For example:

When enabled, the reference agent first reads the lineage overview/router and
all subcluster marker sets together, then reads only the detailed reference
documents needed for this run. It injects a compact reference brief with
objective paper facts, cluster-specific guidance, and cross-cluster subtype
distinctions rather than pasting the whole reference library.

```r
runCASSIA_subclusters(
    marker = macrophage_markers,
    major_cluster_info = "human tumor macrophage",
    output_name = "macrophage_subclustering_reference",
    model = "moonshotai/kimi-k3.1-pro",
    provider = "openrouter",
    tissue = "tumor",
    species = "human",
    use_reference = TRUE,
    reference_model = "moonshotai/kimi-k3.1-pro",
    reference_cell_type_hint = "macrophage"
)
```

To record token usage and provider cost for a run:

```r
resetLLMUsageLog()
runCASSIA_subclusters(..., use_reference = TRUE)
usage <- getLLMUsageSummary(reset = TRUE)
print(usage)
```

For OpenRouter, Cassia records the `usage.cost` value returned by the API.

### Example: Mixed Populations

```r
# For mixed populations
runCASSIA_subclusters(
    marker = marker_sub,
    major_cluster_info = "cd8 t cell mixed with other celltypes",
    output_name = "subclustering_results2",
    model = "anthropic/claude-sonnet-5.6",
    provider = "openrouter",
    tissue = "lung",
    species = "human"
)
```

### Uncertainty Assessment Functions

For more confident results, calculate CS scores using multiple iterations:

**`runCASSIA_n_subcluster()`** - Run multiple annotation iterations:

```r
runCASSIA_n_subcluster(
    n = 5,
    marker = marker_sub,
    major_cluster_info = "cd8 t cell",
    base_output_name = "subclustering_results_n",
    model = "anthropic/claude-sonnet-5.6",
    temperature = 0,
    provider = "openrouter",
    max_workers = 5,
    n_genes = 50,
    tissue = "lung",
    species = "human"
)
```

| Parameter | Description |
|-----------|-------------|
| `n` | Number of iterations to run |
| `base_output_name` | Base name for output files (appended with iteration number) |
| `max_workers` | Number of parallel workers |

**`runCASSIA_similarity_score_batch()`** - Calculate similarity scores across iterations:

```r
similarity_scores <- runCASSIA_similarity_score_batch(
    marker = marker_sub,
    file_pattern = "subclustering_results_n_*.csv",
    output_name = "subclustering_uncertainty",
    max_workers = 6,
    model = "anthropic/claude-sonnet-5.6",
    provider = "openrouter",
    main_weight = 0.5,
    sub_weight = 0.5
)
```

| Parameter | Default | Description |
|-----------|---------|-------------|
| `file_pattern` | - | Glob pattern matching iteration result files |
| `main_weight` | 0.5 | Weight for main cell type similarity |
| `sub_weight` | 0.5 | Weight for subtype similarity |

## Output

| File | Description |
|------|-------------|
| `cd8_subcluster_markers.csv` | Marker genes for each subcluster |
| `{output_name}.csv` | Basic Cassia analysis results |
| `{output_name}.html` | HTML report with visualizations |
| `{base_output_name}_{n}.csv` / `.html` | Results of each iteration from `runCASSIA_n_subcluster()`, with an overview in `iterations_summary.html` |
| `subclustering_uncertainty.csv` | Similarity scores, named after the `output_name` given to `runCASSIA_similarity_score_batch()` (if uncertainty assessment is performed) |
| `subclustering_uncertainty_report.html` | HTML report of the similarity scores |

> **Automatic Report Generation**: An HTML report is automatically generated alongside the CSV output for easy visualization of subclustering results.

### Tips and Recommendations
- Always run the default Cassia analysis first before subclustering
- Adjust clustering resolution based on your data's complexity
- When dealing with mixed populations, specify this in the `major_cluster_info` parameter
- Use the uncertainty assessment for more robust results
