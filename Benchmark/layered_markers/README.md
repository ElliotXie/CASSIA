# Layered (hierarchical DE) markers vs flat markers

Does giving CASSIA several marker lists per subcluster (lineage, subtype, global;
see `compute_hierarchical_marker_sets`) annotate subtypes better than the usual
one-vs-rest list? This folder holds the scripts and the per-case scores.

## Setup

- Datasets: 7 llmcelltypeBench datasets with rubric cases (PBMC CITE-seq, KPMP kidney,
  Wells bone marrow / lymph node / lung, HLCA lung, small intestine; 139 cases).
- A 3-level hierarchy per dataset is built from the Cell Ontology labels
  (`HIERARCHIES` in `run_layered_benchmark.py`). 500 cells per fine type, wilcoxon DE.
- Cluster IDs shown to CASSIA are neutral codes (`c01`, ...).
- Annotation: `cassia annotate --backend devin-cli` (SWE-2 High), 3 replicates per condition.
- Scoring: llmcelltypeBench rubric. "strict" = general type + first detailed call.

## Conditions

| condition | marker input | parent name in prompt |
|---|---|---|
| `flat` | one-vs-rest list | - |
| `layered_anon` | layered lists | none (neutral code) |
| `layered_named` | layered lists | ground-truth parent name |
| `named_global_first` | layered, order global > local > lineage | ground truth |
| `named_no_lineage` | layered, no lineage list | ground truth |
| `layered_cassia_general` | layered lists | CASSIA's own call on the parent group (general type) |
| `layered_cassia` | layered lists | CASSIA's own call on the parent group (first detailed type) |

`run_cassia_parent.py` produces the CASSIA-named parents: it runs DE on the parent
groups, annotates them with the CLI and writes the marker table with those names.

## Results (strict %, mean of 3 replicates)

| dataset           |   flat |   layered_anon |   layered_named |   named_global_first |   named_no_lineage |   layered_cassia_general |   layered_cassia |
|:------------------|-------:|---------------:|----------------:|---------------------:|-------------------:|-------------------------:|-----------------:|
| intestine_ts_2022 |   88.9 |           88.9 |            88.9 |                 88.9 |               81.5 |                     85.2 |             88.9 |
| kidney_kpmp       |   77.1 |           83.3 |            83.3 |                 81.2 |               85.4 |                     70.8 |             72.9 |
| lung_hlca         |   84.8 |           87.9 |            97.0 |                 87.9 |               90.9 |                     84.8 |             69.7 |
| pbmc_hao_citeseq  |   80.6 |           90.3 |            93.1 |                 90.3 |               90.3 |                     91.7 |             79.2 |
| wells_bone_marrow |   72.0 |           86.7 |            88.0 |                 86.7 |               84.0 |                     81.3 |             73.3 |
| wells_lung        |   71.6 |           80.2 |            84.0 |                 81.5 |               72.8 |                     84.0 |             67.9 |
| wells_lymph_node  |   71.6 |           80.2 |            80.2 |                 72.8 |               74.1 |                     76.5 |             66.7 |
| **mean**          | **78.1** |     **85.4** |        **87.8** |             **84.2** |           **82.7** |                 **82.0** |         **74.1** |

Paired per-case comparison with `flat` (139 cases, sign test):

| condition | better | worse | p | mean change |
|---|---|---|---|---|
| `layered_anon` | 25 | 5 | 0.0003 | +8.6 |
| `layered_named` | 27 | 6 | 0.0003 | +10.8 |
| `layered_cassia_general` | 23 | 13 | 0.13 | +6.0 |
| `layered_cassia` | 15 | 25 | 0.15 | -3.4 |

## Conclusions

- The layered marker lists carry the gain; it holds without any parent name.
- A correct parent name adds about 2 points (not significant). A parent name from an
  earlier automatic annotation is often imprecise (a mixed lymphoid group called
  "T cell", glomerular epithelium called "Podocyte") and pulls subclusters toward it.
  Telling the model the name "may be wrong" did not help (tested, reverted).
- So the parent name is opt-in: `include_parent_name=True` / `--include-parent-name`.
- Default layer order (lineage, subtype, global) was best; dropping the lineage list hurt.

An earlier API run (gemini-3.1-flash-lite, PBMC + kidney) is in
`results/api_flashlite_scores_long.csv`; there the weaker model lost on kidney with
named layered markers, consistent with the parent-name effect above.

## Reproduce

```bash
python run_cli_benchmark.py --backend devin-cli --reps 3 --parallel 10 \
  --datasets pbmc_hao_citeseq kidney_kpmp --out results/cli_devin_v1
python run_cassia_parent.py --out results/cli_devin_v1 --datasets pbmc_hao_citeseq kidney_kpmp
python run_cli_benchmark.py --conditions layered_cassia --datasets pbmc_hao_citeseq kidney_kpmp --out results/cli_devin_v1
```

Child processes run with `CREATE_NO_WINDOW` (no console windows on Windows).
