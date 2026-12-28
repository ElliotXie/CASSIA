# `code4paper` — Reproducibility Notes & Figure Scripts

This directory contains plotting scripts associated with:

> Xie, Y. E. et al. *CASSIA: a multi-agent large language model for automated and interpretable cell annotation.* **Nature Communications** 17, 389 (2026). DOI: `10.1038/s41467-025-67084-x`.

## Notes on Published Figures & Supplementary Tables

1. **Figure 2a–b vs. Figure 2c & Source Data (`MOESM6.xlsx`)**:
   - `MOESM6.xlsx` (`Fig2a`, `Fig2b`, `Fig2c`) and the scripts in this directory (`Figure_FullyAccurateBarplot.R`, `Figure_CombinedAccuracyBarplot.R`, `Figure_Heatmap_AnnotationAccuracy.R`) compute per-method accuracies over each method's evaluated subset (`na.rm = TRUE`).
   - Published Figure 2a–b panels reflect coverage-weighted rates (counting tissues unsupported by a given reference method against the full dataset denominator), whereas Figure 2c displays the evaluated-subset average accuracy. Across both conventions—and on strictly matched subsets—CASSIA outperforms all evaluated comparators across all benchmark datasets.
2. **Figure 5a Quality Score Evaluation (`n = 530`)**:
   - The `n = 530` clusters in `MOESM6.xlsx` (`Fig5a`) correspond to the five classic benchmark atlases excluding the Tabula Sapiens `eye` (`n = 32`) and `small intestine` (`n = 21`) tissues, which exhibited upstream dataset/reference-label quality issues and are analyzed separately in **Figure 6a**, **Supplementary Note 2b**, and **Supplementary Data 8**. Quality-score separation remains highly significant with or without these two tissues (`Kruskal-Wallis p < 10^-9`).
3. **Minor Figure & Supplementary Table Clarifications**:
   - **Figure 4b (`Figure_CancerDetectionHeatmap.R`)**: Rows for `Brain_met2` and `Brain_met3` were swapped in the published heatmap label order relative to `Supplementary Data 1`, and cluster-level true/false positives are available directly in `Supplementary Data 1`.
   - **Figure 6c (`MOESM6.xlsx::Fig6c`)**: Column labels for `GPTcelltype4` and `GPTcelltype4o` were swapped relative to the Main Text (page 8: `GPTCelltype4`: `0% / 0%`; `GPTCelltype4o`: `30% / 10%`).
   - **Supplementary Data 6 (Annotation Boost)**: As noted in the sheet footer of `Supplementary Data 6`, 23 problematic clusters were improved and 1 originally correct cluster (`Osteoclast`) shifted from `1.0` to `0.5` (`14/15` preserved).
