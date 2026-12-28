---
title: Annotation Boost (Optional)
---

## Overview

Annotation Boost is an advanced validation tool that enhances annotation confidence through multiple iterations of analysis. It's particularly useful for:
- Validating low-confidence annotations
- Getting detailed insights into specific cell clusters
- Resolving ambiguous cell type assignments
- Generating comprehensive validation reports

## Direct Fused Boost v2 (Recommended for New Annotations)

Fused Boost v2 performs the initial annotation and active marker validation in one workflow. It does **not** require a prior CASSIA result or `full_result_path`. This is the same prompt version and marker-query protocol exposed by `cassia annotate --mode fused-boost` (and the backward-compatible `cassia boost run --mode fused`) in the CLI.

```python
result = CASSIA.runCASSIA(
    marker_list=raw_marker_data,
    tissue="PBMC",
    species="human",
    mode="fused_boost",
    cluster_name="0",
    model="anthropic/claude-sonnet-5.6",
    provider="openrouter",
)

print(result["final_result"])
```

When `mode="fused_boost"`, pass the raw target-vs-rest differential-expression table as `marker_list`, including `gene`, `cluster`, and available statistics such as `avg_log2FC`, `pct.1`, `pct.2`, and `p_val_adj`. Fused Boost must query the marker table at least once before finalizing. Marker queries have no numerical gene cap, matching the benchmarked configuration. `output_name` is optional and `boost_iterations` defaults to 5. The default `mode="standard"` preserves the existing `runCASSIA()` workflow.

The function returns the structured final annotation, artifact paths, LLM call count, token usage, and provider-reported per-cluster cost when available. It writes a Markdown transcript, query tables, final JSON, and `{output_name}_fused_boost/summary.html`. The dedicated Fused Boost report treats this as a primary annotation and presents the final call, ranked alternatives, evidence ledger, active marker-query timeline, and run provenance. HTML formatting is deterministic code and does not add an LLM call or change the annotation.

The existing `runCASSIA_annotationboost()` below remains available when you specifically want to review or refine a prior CASSIA annotation.

## Quick Start

```python
CASSIA.runCASSIA_annotationboost(
    full_result_path = "batch_results_summary.csv",
    marker = marker_data,
    cluster_name = "CD4+ T cell",
    major_cluster_info = "Human PBMC",
    output_name = "Cluster1_report",
    model = "anthropic/claude-sonnet-5.6",
    provider = "openrouter",
)
```

## Boosting Multiple Clusters

Pass a list to `cluster_name` to boost several clusters in one call. Clusters run in parallel (up to `max_workers` at a time), and each gets its own reports:

```python
result = CASSIA.runCASSIA_annotationboost(
    full_result_path = "batch_results_summary.csv",
    marker = marker_data,
    cluster_name = ["3", "7", "12"],
    major_cluster_info = "Human PBMC",
    output_name = "boost/pbmc",
    model = "anthropic/claude-sonnet-5.6",
    provider = "openrouter",
    max_workers = 3,
)

print(result["status"])        # "success", "partial" or "error"
print(result["summary_csv"])   # boost/pbmc_boost_summary.csv
```

Every cluster name is checked before any LLM call, so a typo fails fast instead of after other clusters have finished. `runCASSIA_annotationboost_additional_task()` accepts a list in the same way.

To boost every cluster that scored poorly, set `score_threshold` instead of `cluster_name`:

```python
CASSIA.runCASSIA_annotationboost(
    full_result_path = "batch_results_summary.csv",
    marker = marker_data,
    major_cluster_info = "Human PBMC",
    output_name = "boost/low_score",
    score_threshold = 75,
    model = "anthropic/claude-sonnet-5.6",
    provider = "openrouter",
)
```

Scores come from the output of `runCASSIA_score_batch()`. CASSIA looks for `batch_results_scored.csv` next to `batch_results_summary.csv`; if you saved the scores elsewhere, pass that file as `scored_result_path` (or pass the scored CSV directly as `full_result_path`). If no cluster is below the threshold, nothing is run.

`runCASSIA_pipeline()` runs this whole workflow (batch annotation → quality scoring → boost of clusters below `score_threshold`) in one call; see [Fast Mode](fast-mode.md).

## Input

- Full results CSV from CASSIA batch analysis (`_summary.csv`)
- Original marker gene file (***Ideally use the raw marker file - do not filter!***)
- Cluster context information
- Specific cluster identifier
- (Optional) Conversations JSON file from batch annotation (`_conversations.json`)

## Parameters

### Required Parameters

| Parameter | Description |
|-----------|-------------|
| `full_result_path` | Path to the CASSIA results CSV file (`_summary.csv`) |
| `marker` | Marker gene data (data frame or path). Use the same marker data as the initial analysis (do not filter) |
| `cluster_name` | Exact name of the target cluster to validate, or a list of cluster names to boost several clusters in parallel. Can be omitted when `score_threshold` is set |
| `major_cluster_info` | Context about the dataset (e.g., "Human PBMC", "Mouse Brain") |
| `output_name` | Base name for the output validation report |

### Optional Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `num_iterations` | 10 | Number of validation rounds |
| `model` | - | LLM model to use. Recommended: `anthropic/claude-sonnet-5.6` or better |
| `provider` | - | API provider for the model |
| `conversations_json_path` | `"auto"` | Path to the conversations JSON file, or `"auto"` to auto-detect from `full_result_path` (e.g., `batch_summary.csv` → `batch_conversations.json`) |
| `conversation_history_mode` | `"full"` | How to use prior conversation history: `"full"`, `"final"`, or `"none"` |
| `search_strategy` | `"breadth"` | Strategy for exploring hypotheses: `"breadth"` or `"depth"` |
| `report_style` | `"per_iteration"` | Format of the final report: `"per_iteration"` or `"total_summary"` |
| `reasoning` | - | Reasoning effort level: `"low"`, `"medium"`, `"high"`. For models that support it, such as the OpenAI GPT-6 series |
| `max_workers` | 4 | Maximum clusters boosted at the same time when `cluster_name` holds several clusters |
| `score_threshold` | - | Instead of `cluster_name`, boost every cluster whose quality score is below this value (0-100) |
| `scored_result_path` | - | Output CSV of `runCASSIA_score_batch()`, used with `score_threshold`. Defaults to `{base}_scored.csv` next to `full_result_path` |
| `temperature` | 0 | Sampling temperature (0-1) |
| `species` | `"human"` | Species used for gene ID conversion (`"human"` or `"mouse"`) |
| `auto_convert_ids` | `True` | Convert Ensembl/Entrez gene IDs to gene symbols |
| `additional_task` | `"check if this is a cancer cluster"` | Extra question to answer. Only for `runCASSIA_annotationboost_additional_task()`, whose `num_iterations` defaults to 5 |

## Output

The analysis generates the following output files:
- `{output_name}_summary.html`: HTML report with detailed analysis results and visualizations.
- `{output_name}_raw_conversation.txt`: Raw conversation text containing the full analysis dialogue.

With several clusters, each cluster writes `{output_name}_{cluster}_summary.html` and `{output_name}_{cluster}_raw_conversation.txt`, and `{output_name}_boost_summary.csv` lists every cluster with its status, report paths and any error message.
