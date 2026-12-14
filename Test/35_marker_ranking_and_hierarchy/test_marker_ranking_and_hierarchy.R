# CASSIA Test 35: Marker Ranking and Hierarchical Marker Sets (R)
# ================================================================
# Offline tests (no LLM calls) for the Seurat implementation of the layered /
# hierarchical marker computation and the marker_filters conversion.
#
# Usage:
#     Rscript test_marker_ranking_and_hierarchy.R

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("--file=", "", file_arg), winslash = "/")))
  }
  normalizePath(getwd(), winslash = "/")
}
script_dir <- get_script_dir()
pkg_dir <- normalizePath(file.path(script_dir, "..", "..", "CASSIA_R"), winslash = "/")

suppressPackageStartupMessages({
  pkgload::load_all(pkg_dir, quiet = TRUE, export_all = TRUE)
  library(Seurat)
})

failures <- 0
check <- function(name, ok) {
  cat(if (isTRUE(ok)) "[OK]" else "[X]", name, "\n")
  if (!isTRUE(ok)) failures <<- failures + 1
}

make_three_level_seurat <- function(seed = 1) {
  set.seed(seed)
  genes <- c("PTPRC", "CD3E", "CD8A", "GZMK", "CCR7", "CD4", "MS4A1", "EPCAM", "KRT8", "MUC2", "LGR5", "NOISE")
  spec <- list(
    list("Immune", "T", "CD8_Tem", c("PTPRC", "CD3E", "CD8A", "GZMK")),
    list("Immune", "T", "CD8_Tn", c("PTPRC", "CD3E", "CD8A", "CCR7")),
    list("Immune", "T", "CD4_T", c("PTPRC", "CD3E", "CD4")),
    list("Immune", "B", "B_naive", c("PTPRC", "MS4A1")),
    list("Epithelial", "Goblet", "Goblet", c("EPCAM", "KRT8", "MUC2")),
    list("Epithelial", "Stem", "Stem", c("EPCAM", "KRT8", "LGR5"))
  )
  mats <- list(); meta <- list()
  for (s in spec) {
    m <- matrix(rpois(length(genes) * 30, 0.3), nrow = length(genes), dimnames = list(genes, NULL))
    m[s[[4]], ] <- m[s[[4]], ] + rpois(length(s[[4]]) * 30, 15)
    mats[[length(mats) + 1]] <- m
    meta[[length(meta) + 1]] <- data.frame(major = rep(s[[1]], 30), minor = s[[2]], fine = s[[3]])
  }
  counts <- do.call(cbind, mats)
  colnames(counts) <- paste0("cell", seq_len(ncol(counts)))
  md <- do.call(rbind, meta)
  rownames(md) <- colnames(counts)
  obj <- CreateSeuratObject(counts = counts, meta.data = md)
  NormalizeData(obj, verbose = FALSE)
}

obj <- make_three_level_seurat()

# --- single parent, three modes --------------------------------------------
sub <- compute_subcluster_marker_sets(obj, parent_col = "minor", parent_label = "T",
                                      subcluster_col = "fine", n_genes = 5)
cm <- sub$combined_markers
check("dispatches Seurat objects to the R implementation", identical(sub$metadata$test_use, "wilcox"))
check("one combined row per T subcluster", setequal(cm$cluster, c("CD8_Tem", "CD8_Tn", "CD4_T")))
tem <- cm[cm$cluster == "CD8_Tem", ]
check("local markers of CD8_Tem start with GZMK", strsplit(tem$local_markers, ", ")[[1]][1] == "GZMK")
check("target-vs-background markers contain lineage genes",
      all(c("PTPRC", "CD3E") %in% strsplit(tem$target_vs_background_markers, ", ")[[1]]))
check("sibling-free comparison label",
      grepl("sibling subclusters excluded", sub$target_vs_background_markers$comparison[1]))

# --- three-level hierarchy -------------------------------------------------
tmp <- file.path(tempdir(), "cassia_hier_test")
hier <- compute_hierarchical_marker_sets(obj, level_cols = c("major", "minor", "fine"),
                                         n_genes = 5, output_dir = tmp)
hc <- hier$combined_markers
check("levels 0, 1 and 2 present", setequal(unique(hc$level), 0:2))
check("top level has cluster-vs-rest markers",
      grepl("PTPRC", hc$global_relabel_markers[hc$level == 0 & hc$cluster == "Immune"]))
row <- hc[hc$level == 2 & hc$cluster == "CD8_Tem", ]
check("level-2 node keeps parent and path", row$parent == "T" && row$path == "Immune > T > CD8_Tem")
check("level-2 local markers", strsplit(row$local_markers, ", ")[[1]][1] == "GZMK")
b <- hc[hc$level == 2 & hc$cluster == "B_naive", ]
check("only-child node has no local list but keeps lineage list",
      b$local_markers == "" && grepl("MS4A1", b$target_vs_background_markers))
check("CSV written", file.exists(file.path(tmp, "hierarchical_markers.csv")))
check("columns match the Python output",
      identical(names(hc), c("level", "parent", "cluster", "path", "parent_path", "markers",
                             "target_vs_background_markers", "local_markers", "global_relabel_markers")))

# --- marker_filters conversion ---------------------------------------------
check("NULL filters stay NULL", is.null(.cassia_marker_filters(NULL)))
check("FALSE filters stay FALSE", isFALSE(.cassia_marker_filters(FALSE)))
f <- .cassia_marker_filters(list(min_log2fc = 0.5, min_pct = NA))
check("named list becomes a Python dict with None for NA",
      inherits(f, "python.builtin.dict") &&
        reticulate::py_to_r(f$get("min_log2fc")) == 0.5 &&
        is.null(reticulate::py_to_r(f$get("min_pct"))))
check("unnamed filters are rejected",
      inherits(try(.cassia_marker_filters(list(0.5)), silent = TRUE), "try-error"))

cat("\n", if (failures == 0) "All R tests passed" else paste(failures, "R test(s) failed"), "\n")
quit(status = if (failures == 0) 0 else 1)
