# Layered / hierarchical marker computation for Seurat objects.
#
# These functions mirror the Python compute_subcluster_marker_sets() and
# compute_hierarchical_marker_sets() (which work on AnnData) using
# Seurat::FindMarkers, and return tables in the same format so they can be
# passed straight to runCASSIA_batch() or runCASSIA_subclusters().

.cassia_layer_columns <- c(
  target_vs_background = "target_vs_background_markers",
  local = "local_markers",
  global_relabel = "global_relabel_markers"
)

.require_seurat <- function(fn) {
  if (!requireNamespace("Seurat", quietly = TRUE)) {
    stop(fn, " needs the Seurat package for Seurat objects. Install it with install.packages('Seurat').",
         call. = FALSE)
  }
}

.scanpy_to_seurat_test <- function(method) {
  switch(method,
         "wilcoxon" = "wilcox",
         "t-test" = "t",
         "t-test_overestim_var" = "t",
         "logreg" = "LR",
         method)
}

# Rank one FindMarkers result and return the top rows in the long format.
.cassia_rank_findmarkers <- function(res, mode, subcluster, comparison, n_genes,
                                     min_log2fc, max_p_val_adj, rank_by,
                                     min_pct = NULL) {
  if (is.null(res) || nrow(res) == 0) return(NULL)
  res$gene <- rownames(res)
  lfc_col <- intersect(c("avg_log2FC", "avg_logFC"), names(res))[1]
  res$avg_log2FC <- res[[lfc_col]]
  if (!is.null(min_log2fc)) res <- res[res$avg_log2FC >= min_log2fc, , drop = FALSE]
  if (!is.null(max_p_val_adj)) res <- res[res$p_val_adj <= max_p_val_adj, , drop = FALSE]
  if (!is.null(min_pct)) res <- res[res$pct.1 >= min_pct, , drop = FALSE]
  if (nrow(res) == 0) return(NULL)

  ord <- switch(rank_by,
    "p_val_adj" = order(res$p_val_adj, -res$avg_log2FC),
    "avg_log2FC" = order(-res$avg_log2FC, res$p_val_adj),
    "pct_diff" = order(-(res$pct.1 - res$pct.2), -res$avg_log2FC),
    "logfc_pval" = order(-(res$avg_log2FC * -log10(pmax(res$p_val_adj, 1e-300))), -res$avg_log2FC),
    stop("rank_by must be one of 'p_val_adj', 'avg_log2FC', 'pct_diff', 'logfc_pval'")
  )
  res <- utils::head(res[ord, , drop = FALSE], n_genes)
  data.frame(
    mode = mode,
    subcluster = as.character(subcluster),
    comparison = comparison,
    rank = seq_len(nrow(res)),
    gene = res$gene,
    avg_log2FC = res$avg_log2FC,
    pct.1 = res$pct.1,
    pct.2 = res$pct.2,
    p_val = res$p_val,
    p_val_adj = res$p_val_adj,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

.cassia_find_markers <- function(object, cells_1, cells_2, test_use, findmarkers_args) {
  if (length(cells_1) < 3 || length(cells_2) < 3) return(NULL)
  args <- c(list(object = object, ident.1 = cells_1, ident.2 = cells_2,
                 test.use = test_use, only.pos = TRUE, verbose = FALSE),
            findmarkers_args)
  tryCatch(do.call(Seurat::FindMarkers, args), error = function(e) {
    warning("FindMarkers failed: ", conditionMessage(e), call. = FALSE)
    NULL
  })
}

.cassia_combined_row <- function(long, subclusters, parent_label, n_genes) {
  rows <- lapply(subclusters, function(s) {
    pick <- function(mode) {
      if (is.null(long) || nrow(long) == 0) return("")
      g <- long$gene[long$subcluster == s & long$mode == mode]
      paste(utils::head(unique(g), n_genes), collapse = ", ")
    }
    local <- pick("local")
    global <- pick("global_relabel")
    bg <- pick("target_vs_background")
    sections <- c(
      if (nzchar(local)) paste0("local markers: ", local),
      if (nzchar(global)) paste0("global relabel markers: ", global),
      if (nzchar(bg)) paste0("target-vs-background markers: ", bg)
    )
    data.frame(
      cluster = s,
      parent = as.character(parent_label),
      markers = paste(sections, collapse = " | "),
      local_markers = local,
      global_relabel_markers = global,
      target_vs_background_markers = bg,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

#' Compute Subcluster Marker Sets from a Seurat Object
#'
#' Seurat version of \code{compute_subcluster_marker_sets}. For every subcluster of
#' one parent population it computes three marker lists with
#' \code{Seurat::FindMarkers}:
#' \describe{
#'   \item{local}{subcluster vs its sibling subclusters inside the parent}
#'   \item{global_relabel}{subcluster vs every other cell in the object}
#'   \item{target_vs_background}{subcluster vs cells outside the parent; siblings excluded}
#' }
#'
#' @param object A Seurat object holding parent labels and subcluster labels in its metadata.
#' @param parent_col Metadata column with the broad (parent) labels.
#' @param parent_label Parent population to analyze.
#' @param subcluster_col Metadata column with subcluster labels for the parent's cells.
#' @param modes Marker modes to compute (default: all three).
#' @param n_genes Ranked marker genes kept per subcluster per mode (default: 50).
#' @param test_use Test passed to \code{FindMarkers} (default: "wilcox").
#' @param min_log2fc Minimum log2 fold change kept (default: 0.25; NULL for none).
#' @param max_p_val_adj Maximum adjusted p-value kept (default: 0.05; NULL for none).
#' @param min_pct Minimum fraction of target cells expressing the gene (default: 0.1; NULL for none).
#' @param rank_by How to order genes: "avg_log2FC" (default, ties broken by
#'   adjusted p-value), "p_val_adj", "pct_diff" or "logfc_pval".
#' @param output_dir Optional directory for CSV outputs.
#' @param ... Further arguments for \code{Seurat::FindMarkers}, e.g. \code{assay},
#'   \code{min.pct}, \code{logfc.threshold}, \code{max.cells.per.ident}.
#'
#' @return A list with \code{local_markers}, \code{global_relabel_markers},
#'   \code{target_vs_background_markers} (long tables), \code{combined_markers}
#'   (one row per subcluster, usable as \code{runCASSIA_batch} input) and \code{metadata}.
#' @export
compute_subcluster_marker_sets_seurat <- function(object,
                                                  parent_col,
                                                  parent_label,
                                                  subcluster_col,
                                                  modes = c("local", "global_relabel", "target_vs_background"),
                                                  n_genes = 50,
                                                  test_use = "wilcox",
                                                  min_log2fc = 0.25,
                                                  max_p_val_adj = 0.05,
                                                  rank_by = "avg_log2FC",
                                                  min_pct = 0.1,
                                                  output_dir = NULL,
                                                  ...) {
  .require_seurat("compute_subcluster_marker_sets_seurat")
  modes <- match.arg(modes, c("local", "global_relabel", "target_vs_background"), several.ok = TRUE)
  meta <- object[[]]
  for (col in c(parent_col, subcluster_col)) {
    if (!col %in% names(meta)) stop("Column '", col, "' not found in the Seurat metadata")
  }
  findmarkers_args <- list(...)
  cells <- rownames(meta)
  parent <- as.character(meta[[parent_col]])
  sub <- as.character(meta[[subcluster_col]])
  in_parent <- !is.na(parent) & parent == as.character(parent_label)
  if (!any(in_parent)) stop("No cells found where ", parent_col, " == '", parent_label, "'")

  sub_factor <- meta[[subcluster_col]][in_parent]
  subclusters <- if (is.factor(sub_factor)) {
    intersect(levels(sub_factor), unique(as.character(sub_factor)))
  } else {
    unique(as.character(sub_factor))
  }
  subclusters <- subclusters[!is.na(subclusters)]

  tables <- list(local = list(), global_relabel = list(), target_vs_background = list())
  for (s in subclusters) {
    target <- cells[in_parent & sub == s]
    if ("local" %in% modes && length(subclusters) >= 2) {
      tables$local[[s]] <- .cassia_rank_findmarkers(
        .cassia_find_markers(object, target, cells[in_parent & sub != s], test_use, findmarkers_args),
        "local", s, paste0(s, " vs sibling subclusters inside ", parent_label),
        n_genes, min_log2fc, max_p_val_adj, rank_by, min_pct)
    }
    if ("global_relabel" %in% modes) {
      tables$global_relabel[[s]] <- .cassia_rank_findmarkers(
        .cassia_find_markers(object, target, setdiff(cells, target), test_use, findmarkers_args),
        "global_relabel", s, paste0(s, " relabeled into full object vs rest"),
        n_genes, min_log2fc, max_p_val_adj, rank_by, min_pct)
    }
    if ("target_vs_background" %in% modes) {
      tables$target_vs_background[[s]] <- .cassia_rank_findmarkers(
        .cassia_find_markers(object, target, cells[!in_parent], test_use, findmarkers_args),
        "target_vs_background", s,
        paste0(s, " vs cells outside ", parent_label, "; sibling subclusters excluded"),
        n_genes, min_log2fc, max_p_val_adj, rank_by, min_pct)
    }
  }

  bind <- function(x) {
    x <- Filter(Negate(is.null), x)
    if (length(x) == 0) return(data.frame())
    out <- do.call(rbind, x)
    rownames(out) <- NULL
    out
  }
  long <- lapply(tables, bind)
  all_long <- do.call(rbind, Filter(function(d) nrow(d) > 0, long))
  combined <- .cassia_combined_row(all_long, subclusters, parent_label, n_genes)

  result <- list(
    local_markers = long$local,
    global_relabel_markers = long$global_relabel,
    target_vs_background_markers = long$target_vs_background,
    combined_markers = combined,
    metadata = list(
      parent_col = parent_col, parent_label = as.character(parent_label),
      subcluster_col = subcluster_col, subclusters = subclusters, modes = modes,
      n_genes = n_genes, test_use = test_use, rank_by = rank_by, min_pct = min_pct,
      n_parent_cells = sum(in_parent), n_total_cells = length(cells)
    )
  )

  if (!is.null(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    for (key in c("local_markers", "global_relabel_markers", "target_vs_background_markers", "combined_markers")) {
      utils::write.csv(result[[key]], file.path(output_dir, paste0(key, ".csv")), row.names = FALSE)
    }
  }
  result
}

#' Compute Marker Sets for a Cell-Type Hierarchy from a Seurat Object
#'
#' Seurat version of \code{compute_hierarchical_marker_sets}. Takes nested label
#' columns (broadest first, e.g. \code{c("major", "minor", "subtype")}) and, for
#' every parent node at each level, computes the three marker views of
#' \code{compute_subcluster_marker_sets_seurat} for its children. Top-level clusters
#' get one cluster-vs-rest list, stored as \code{global_relabel_markers}.
#'
#' Child labels only need to be unique within their parent: nodes are tracked by
#' their full path (e.g. "T cell > CD8 T > CD8 Tem"). The \code{cluster} column is
#' the child label, or the full path when a label repeats at one level.
#'
#' @param object A Seurat object.
#' @param level_cols Metadata columns from broadest to finest level.
#' @param modes Marker modes for non-top levels (default: all three).
#' @param n_genes Ranked marker genes kept per node per mode (default: 50).
#' @param test_use Test passed to \code{FindMarkers} (default: "wilcox").
#' @param min_log2fc Minimum log2 fold change kept (default: 0.25).
#' @param max_p_val_adj Maximum adjusted p-value kept (default: 0.05).
#' @param rank_by Gene ordering; see \code{compute_subcluster_marker_sets_seurat}.
#' @param min_cells Children with fewer cells are skipped (default: 3).
#' @param include_top_level Also compute top-level cluster-vs-rest markers (default: TRUE).
#' @param path_sep Separator used in node paths (default: " > ").
#' @param output_dir Optional directory for CSV outputs.
#' @param ... Further arguments for \code{Seurat::FindMarkers}.
#'
#' @return A list with \code{combined_markers} (one row per node with level, parent,
#'   cluster, path and the per-layer marker columns; usable as \code{runCASSIA_batch}
#'   input), \code{by_level}, \code{long_markers} and \code{metadata}.
#' @export
compute_hierarchical_marker_sets_seurat <- function(object,
                                                    level_cols,
                                                    modes = c("local", "global_relabel", "target_vs_background"),
                                                    n_genes = 50,
                                                    test_use = "wilcox",
                                                    min_log2fc = 0.25,
                                                    max_p_val_adj = 0.05,
                                                    rank_by = "avg_log2FC",
                                                    min_pct = 0.1,
                                                    min_cells = 3,
                                                    include_top_level = TRUE,
                                                    path_sep = " > ",
                                                    output_dir = NULL,
                                                    ...) {
  .require_seurat("compute_hierarchical_marker_sets_seurat")
  if (length(level_cols) < 1) stop("level_cols must name at least one metadata column")
  if (length(level_cols) < 2 && !include_top_level) stop("Need at least two levels when include_top_level = FALSE")
  meta <- object[[]]
  missing <- setdiff(level_cols, names(meta))
  if (length(missing)) stop("Columns not found in the Seurat metadata: ", paste(missing, collapse = ", "))

  path_cols <- paste0(".cassia_level", seq_along(level_cols) - 1L, "_path")
  current <- NULL
  for (i in seq_along(level_cols)) {
    lab <- as.character(meta[[level_cols[i]]])
    current <- if (is.null(current)) lab else paste0(current, path_sep, lab)
    object[[path_cols[i]]] <- current
  }
  meta <- object[[]]
  cells <- rownames(meta)
  findmarkers_args <- list(...)

  combined <- list()
  long <- list()
  skipped <- list()

  if (include_top_level) {
    top <- as.character(meta[[path_cols[1]]])
    counts <- table(top)
    groups <- names(counts)[counts >= min_cells]
    if (length(groups) >= 2) {
      top_long <- do.call(rbind, Filter(Negate(is.null), lapply(groups, function(g) {
        target <- cells[top == g]
        .cassia_rank_findmarkers(
          .cassia_find_markers(object, target, setdiff(cells, target), test_use, findmarkers_args),
          "global_relabel", g, paste0(g, " vs all other cells"),
          n_genes, min_log2fc, max_p_val_adj, rank_by, min_pct)
      })))
      tab <- .cassia_combined_row(top_long, groups, "", n_genes)
      tab$level <- 0L
      combined[[length(combined) + 1]] <- tab
      if (!is.null(top_long)) {
        top_long$level <- 0L
        top_long$parent <- ""
        long[[length(long) + 1]] <- top_long
      }
    } else {
      skipped[[length(skipped) + 1]] <- list(level = 0, parent = "", reason = "fewer than two top-level clusters")
    }
  }

  if (length(level_cols) >= 2) {
    for (level in 2:length(level_cols)) {
      parent_col <- path_cols[level - 1]
      child_col <- path_cols[level]
      parents <- unique(as.character(meta[[parent_col]]))
      for (p in parents) {
        in_parent <- as.character(meta[[parent_col]]) == p
        child_counts <- table(as.character(meta[[child_col]][in_parent]))
        keep <- names(child_counts)[child_counts >= min_cells]
        if (length(keep) == 0) {
          skipped[[length(skipped) + 1]] <- list(level = level - 1, parent = p,
                                                 reason = paste0("no child with >= ", min_cells, " cells"))
          next
        }
        node_modes <- if (length(keep) < 2) setdiff(modes, "local") else modes
        if (length(keep) < 2 && "local" %in% modes) {
          skipped[[length(skipped) + 1]] <- list(level = level - 1, parent = p,
                                                 reason = "single child; local markers skipped")
        }
        if (length(node_modes) == 0) next
        node_cells <- cells[!in_parent | as.character(meta[[child_col]]) %in% keep]
        res <- compute_subcluster_marker_sets_seurat(
          subset(object, cells = node_cells),
          parent_col = parent_col, parent_label = p, subcluster_col = child_col,
          modes = node_modes, n_genes = n_genes, test_use = test_use,
          min_log2fc = min_log2fc, max_p_val_adj = max_p_val_adj, rank_by = rank_by,
          min_pct = min_pct,
          ...
        )
        tab <- res$combined_markers
        tab$level <- level - 1L
        combined[[length(combined) + 1]] <- tab
        for (key in c("local_markers", "global_relabel_markers", "target_vs_background_markers")) {
          d <- res[[key]]
          if (is.data.frame(d) && nrow(d) > 0) {
            d$level <- level - 1L
            d$parent <- p
            long[[length(long) + 1]] <- d
          }
        }
      }
    }
  }

  if (length(combined) == 0) stop("No hierarchy node had enough cells to compute markers")
  combined <- do.call(rbind, combined)
  rownames(combined) <- NULL
  combined$path <- combined$cluster
  combined$parent_path <- combined$parent
  leaf <- vapply(strsplit(combined$path, path_sep, fixed = TRUE), function(x) x[length(x)], character(1))
  combined$parent <- vapply(strsplit(combined$parent_path, path_sep, fixed = TRUE),
                            function(x) if (length(x)) x[length(x)] else "", character(1))
  dup <- stats::ave(leaf, combined$level, FUN = function(x) duplicated(x) | duplicated(x, fromLast = TRUE)) == "TRUE"
  combined$cluster <- ifelse(dup, combined$path, leaf)
  combined <- combined[, c("level", "parent", "cluster", "path", "parent_path", "markers",
                           "target_vs_background_markers", "local_markers", "global_relabel_markers")]

  long_markers <- if (length(long)) do.call(rbind, long) else data.frame()
  rownames(long_markers) <- NULL
  by_level <- split(combined, combined$level)

  result <- list(
    combined_markers = combined,
    by_level = by_level,
    long_markers = long_markers,
    metadata = list(level_cols = level_cols, modes = modes, n_genes = n_genes, test_use = test_use,
                    rank_by = rank_by, min_pct = min_pct, min_cells = min_cells, path_sep = path_sep,
                    include_top_level = include_top_level, n_nodes = nrow(combined),
                    skipped = skipped)
  )

  if (!is.null(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(combined, file.path(output_dir, "hierarchical_markers.csv"), row.names = FALSE)
    if (nrow(long_markers)) {
      utils::write.csv(long_markers, file.path(output_dir, "hierarchical_markers_long.csv"), row.names = FALSE)
    }
  }
  result
}

#' Compute Marker Sets for a Cell-Type Hierarchy
#'
#' Walks a nested set of label columns (broadest first) and, for every parent node,
#' computes three marker lists for its children: vs siblings (\code{local}), vs
#' cells outside the parent (\code{target_vs_background}) and vs all other cells
#' (\code{global_relabel}). Accepts a Seurat object (uses
#' \code{compute_hierarchical_marker_sets_seurat}) or an AnnData object / .h5ad path
#' (uses the Python implementation with scanpy).
#'
#' @param data A Seurat object, an AnnData object, or a path to a .h5ad file.
#' @param level_cols Label columns from broadest to finest level.
#' @param modes Marker modes (default: all three).
#' @param n_genes Ranked marker genes kept per node per mode (default: 50).
#' @param method Scanpy method ("wilcoxon", "t-test", ...). For Seurat objects it is
#'   mapped to the matching \code{FindMarkers} test.
#' @param min_log2fc Minimum log2 fold change kept (default: 0.25).
#' @param max_p_val_adj Maximum adjusted p-value kept (default: 0.05).
#' @param rank_by Gene ordering: "avg_log2FC" (default), "p_val_adj", "logfc_pval",
#'   "pct_diff" ("score", scanpy's own order, is AnnData only).
#' @param min_pct Minimum fraction of target cells expressing the gene (default: 0.1).
#' @param min_cells Children with fewer cells are skipped (default: 3).
#' @param include_top_level Also compute top-level cluster-vs-rest markers (default: TRUE).
#' @param output_dir Optional directory for CSV outputs.
#' @param ... Extra arguments for the Seurat implementation (e.g. \code{assay},
#'   \code{max.cells.per.ident}).
#'
#' @return A list with \code{combined_markers}, \code{by_level}, \code{long_markers}
#'   and \code{metadata}. \code{combined_markers} can be passed to
#'   \code{runCASSIA_batch} directly.
#' @export
compute_hierarchical_marker_sets <- function(data,
                                             level_cols,
                                             modes = c("local", "global_relabel", "target_vs_background"),
                                             n_genes = 50L,
                                             method = "wilcoxon",
                                             min_log2fc = 0.25,
                                             max_p_val_adj = 0.05,
                                             rank_by = "avg_log2FC",
                                             min_pct = 0.1,
                                             min_cells = 3L,
                                             include_top_level = TRUE,
                                             output_dir = NULL,
                                             ...) {
  if (inherits(data, "Seurat")) {
    return(compute_hierarchical_marker_sets_seurat(
      data, level_cols = level_cols, modes = modes, n_genes = n_genes,
      test_use = .scanpy_to_seurat_test(method), min_log2fc = min_log2fc,
      max_p_val_adj = max_p_val_adj, rank_by = rank_by, min_pct = min_pct,
      min_cells = min_cells, include_top_level = include_top_level, output_dir = output_dir, ...
    ))
  }
  .require_python("compute_hierarchical_marker_sets")
  py_cassia$compute_hierarchical_marker_sets(
    data = data,
    level_cols = as.list(level_cols),
    modes = as.list(modes),
    n_genes = as.integer(n_genes),
    method = method,
    min_log2fc = min_log2fc,
    max_p_val_adj = max_p_val_adj,
    rank_by = rank_by,
    min_pct = min_pct,
    min_cells = as.integer(min_cells),
    include_top_level = include_top_level,
    output_dir = output_dir
  )
}
