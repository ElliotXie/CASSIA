# CASSIA Test 34: Multi-cluster Annotation Boost from R (GitHub Issue #26)
#
# Checks that the R wrapper passes a vector of clusters through to Python,
# boosts each one, and returns the per-cluster results. LLM calls are stubbed,
# so no API key is needed.
#
# Run from the repository root with:
#   Rscript Test/34_multi_cluster_boost/test_multi_cluster_boost.R
stopifnot(requireNamespace("reticulate", quietly = TRUE))

Sys.setenv(RETICULATE_PYTHON = Sys.which("python"))
python_dir <- normalizePath("CASSIA_R/inst/python", winslash = "/", mustWork = TRUE)
cassia <- reticulate::import_from_path("CASSIA", path = python_dir)

# Load the R wrappers without running .onLoad, and point them at the synced Python code.
wrappers <- new.env()
sys.source("CASSIA_R/R/annotator.R", envir = wrappers)
assign("py_cassia", cassia, envir = wrappers)

# Stub the LLM loop and the summary writer.
reticulate::py_run_string("
import CASSIA.agents.annotation_boost.annotation_boost as _ab
from pathlib import Path as _Path

def _fake_iterative(**kwargs):
    msgs = [{'role': 'user', 'content': 'prompt'},
            {'role': 'assistant', 'content': 'FINAL ANNOTATION COMPLETED'}]
    return 'FINAL ANNOTATION COMPLETED', msgs

def _fake_summary(conversation, path, *args, **kwargs):
    _Path(path).write_text('<html>stub</html>', encoding='utf-8')
    return path

_ab.iterative_marker_analysis = _fake_iterative
_ab.generate_summary_report = _fake_summary
")

test_dir <- tempfile("cassia_multi_boost_")
dir.create(test_dir)
on.exit(unlink(test_dir, recursive = TRUE), add = TRUE)

results_path <- file.path(test_dir, "run_summary.csv")
write.csv(data.frame(
  "Cluster ID" = c(0, 3, 7),
  "Predicted General Cell Type" = c("T cell", "Macrophage", "B cell"),
  "Marker List" = c("CD3D, CD3E", "LST1, C1QA", "MS4A1, CD79A"),
  check.names = FALSE
), results_path, row.names = FALSE)

markers <- data.frame(
  cluster = factor(c("0", "0", "3", "3", "7", "7")),
  gene = c("CD3D", "CD3E", "LST1", "C1QA", "MS4A1", "CD79A"),
  avg_log2FC = c(3.0, 2.8, 2.9, 2.5, 3.1, 2.7),
  pct.1 = c(0.9, 0.85, 0.9, 0.8, 0.88, 0.8),
  pct.2 = c(0.05, 0.05, 0.05, 0.04, 0.03, 0.03),
  p_val = rep(1e-30, 6),
  p_val_adj = rep(1e-25, 6),
  check.names = FALSE
)

out <- file.path(test_dir, "pbmc")

# Numeric vector, as R users usually write cluster IDs.
res <- wrappers$runCASSIA_annotationboost(
  full_result_path = results_path,
  marker = markers,
  cluster_name = c(3, 7),
  major_cluster_info = "Human PBMC",
  output_name = out,
  num_iterations = 1,
  conversations_json_path = NULL,
  auto_convert_ids = FALSE,
  max_workers = 2
)
stopifnot(identical(res$status, "success"))
stopifnot(setequal(names(res$results), c("3", "7")))
stopifnot(file.exists(paste0(out, "_3_summary.html")))
stopifnot(file.exists(paste0(out, "_7_summary.html")))
summary_tbl <- read.csv(res$summary_csv, check.names = FALSE)
stopifnot(identical(as.integer(summary_tbl[["Cluster ID"]]), c(3L, 7L)))

# Single cluster keeps the old behaviour.
single <- wrappers$runCASSIA_annotationboost(
  full_result_path = results_path,
  marker = markers,
  cluster_name = "0",
  major_cluster_info = "Human PBMC",
  output_name = file.path(test_dir, "single"),
  num_iterations = 1,
  conversations_json_path = NULL,
  auto_convert_ids = FALSE
)
stopifnot(identical(single$status, "success"))
stopifnot(is.null(single$results))

# Unknown clusters are all reported up front.
err <- tryCatch(
  wrappers$runCASSIA_annotationboost(
    full_result_path = results_path,
    marker = markers,
    cluster_name = c("3", "99"),
    major_cluster_info = "Human PBMC",
    output_name = file.path(test_dir, "bad"),
    conversations_json_path = NULL
  ),
  error = function(e) conditionMessage(e)
)
stopifnot(is.character(err), grepl("99", err, fixed = TRUE))

# score_threshold picks the low-scoring clusters from the sibling _scored.csv.
scored <- read.csv(results_path, check.names = FALSE)
scored$Score <- c(92, 60, 70)
write.csv(scored, file.path(test_dir, "run_scored.csv"), row.names = FALSE)
low <- wrappers$runCASSIA_annotationboost(
  full_result_path = results_path,
  marker = markers,
  major_cluster_info = "Human PBMC",
  output_name = file.path(test_dir, "low"),
  num_iterations = 1,
  conversations_json_path = NULL,
  auto_convert_ids = FALSE,
  score_threshold = 75
)
stopifnot(identical(low$status, "success"))
stopifnot(identical(as.integer(unlist(low$clusters)), c(3L, 7L)))

cat("[OK] Test 34 (R multi-cluster annotation boost) passed\n")
