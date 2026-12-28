# Wrapper checks with a stubbed Python module. No Python or LLM call is made.

file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
test_file <- normalizePath(sub("^--file=", "", file_arg[[1]]), mustWork = TRUE)
root <- normalizePath(file.path(dirname(test_file), "../.."), mustWork = TRUE)
env <- new.env(parent = globalenv())
sys.source(file.path(root, "CASSIA_R", "R", "annotator.R"), envir = env)
env$.require_python <- function(...) invisible(TRUE)
if (!exists(".cassia_marker_filters", envir = env)) env$.cassia_marker_filters <- function(x) x

captured <- NULL
record <- function(value) function(...) {
  captured <<- list(...)
  value
}
annotation <- list(
  list(main_cell_type = "T cell", sub_cell_types = list("CD4"), possible_mixed_cell_types = list(),
       num_markers = 2, iterations = 1),
  list(list("Final Annotation Agent", "text")),
  list(reference_used = FALSE)
)
env$py_cassia <- list(
  runCASSIA = record(annotation),
  runCASSIA_n_times = record(list("0" = annotation)),
  runCASSIA_pipeline = record(NULL),
  symphonyCompare = record(list(consensus = "T cell"))
)

# A plain call works and uses the standard mode
result <- env$runCASSIA(marker_list = c("CD3D", "CD4"), tissue = "blood", species = "human")
stopifnot(result$main_cell_type == "T cell")
stopifnot(identical(captured$mode, "standard"), captured$boost_iterations == 5L)

result <- env$runCASSIA_n_times(n = 1, tissue = "blood", species = "human", additional_info = NULL,
                                marker_list = c("CD3D", "CD4"), reasoning = "low")
stopifnot(result[[1]]$analysis_result$main_cell_type == "T cell", captured$reasoning == "low")

env$runCASSIA_pipeline("out", "blood", "human", "markers.csv", search_strategy = "depth")
stopifnot(captured$search_strategy == "depth")

env$symphonyCompare("blood", c("T cell", "B cell"), c("CD3D", "CD4"))
stopifnot(captured$model_preset %in% c("budget", "premium"))

message("R wrapper tests passed")
