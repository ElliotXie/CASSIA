# Fast wrapper smoke test for direct Fused Boost. No Python or LLM call is made.

file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
test_file <- normalizePath(sub("^--file=", "", file_arg[[1]]), mustWork = TRUE)
root <- normalizePath(file.path(dirname(test_file), "../.."), mustWork = TRUE)
wrapper_file <- file.path(root, "CASSIA_R", "R", "annotator.R")
wrapper_env <- new.env(parent = globalenv())
sys.source(wrapper_file, envir = wrapper_env)

captured <- NULL
wrapper_env$py_cassia <- list(
  runCASSIA = function(...) {
    captured <<- list(...)
    list(status = "completed", final_result = list(final_cell_type = "T cell"))
  }
)

result <- wrapper_env$runCASSIA(
  marker_list = "markers.csv",
  tissue = "PBMC",
  species = "human",
  mode = "fused_boost",
  cluster_name = 0,
  output_name = "cluster_0"
)

stopifnot(result$status == "completed")
stopifnot(captured$cluster_name == "0")
stopifnot(identical(captured$mode, "fused_boost"))
stopifnot(!exists("runCASSIA_fused_annotationboost", envir = wrapper_env))
stopifnot(!exists("runCASSIA_annotationboost_fused", envir = wrapper_env))

message("Fused Annotation Boost R wrapper tests passed")
