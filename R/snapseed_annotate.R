#' Hierarchical marker-based cluster labels (snapseed method)
#'
#' R version of snapseed, the labeling method of the Human Neural Organoid Cell Atlas
#' (He et al. 2024, Nature). At each level of the marker hierarchy every cluster gets a score
#' per cell type: the highest AUROC among the type's marker genes (cluster cells vs the other
#' cells compared at that level) times the highest detection rate among them (share of the
#' cluster's cells with expression > 0). The cluster takes the best-scoring type. Subtypes are
#' then scored using only the cells of clusters given the same parent type; when a parent holds
#' a single cluster, its subtypes are scored against all other cells. Marker genes missing from
#' `expr` are skipped, and a type with no markers left is not scored.
#'
#' @param expr Cells x genes matrix (dense or dgCMatrix) of normalized expression of the marker genes.
#' @param clusters Cluster per cell (rows of `expr`).
#' @param hierarchy Nested list as read from the snapseed YAML: type -> list(marker_genes, subtypes).
#' @return data.frame, one row per cluster: `label` (deepest type), `path` (types from the top
#'   level down) and, for each level d, `level<d>`, `score<d>`, `runner_up<d>`, `runner_up_score<d>`.
#' @export
snapseed_annotate <- function(expr, clusters, hierarchy) {
  clusters  <- droplevels(as.factor(clusters))
  cl_chr    <- as.character(clusters)
  calls     <- list()

  # AUROC and detection rate per marker gene (rows) and cluster (columns)
  gene_stats <- function(genes, cl_ids, comp) {
    grp  <- factor(cl_chr[comp], levels = cl_ids)
    keep <- !is.na(grp)
    n1   <- as.numeric(tabulate(grp[keep], nbins = length(cl_ids)))   # double: n1 * n2 exceeds the integer range
    n2   <- length(comp) - n1
    auc  <- det <- matrix(NA_real_, length(genes), length(cl_ids), dimnames = list(genes, cl_ids))
    for (g in genes) {
      x  <- as.numeric(expr[comp, g])
      rk <- rank(x)
      r1 <- as.numeric(rowsum(rk[keep], grp[keep], reorder = TRUE))
      auc[g, ] <- (r1 - n1 * (n1 + 1) / 2) / (n1 * n2)
      det[g, ] <- as.numeric(rowsum(as.numeric(x[keep] > 0), grp[keep], reorder = TRUE)) / n1
    }
    list(auc = auc, det = det)
  }

  assign_level <- function(nodes, cl_ids, depth) {
    comp  <- if (length(cl_ids) > 1) which(cl_chr %in% cl_ids) else seq_len(nrow(expr))
    marks <- lapply(nodes, function(n) intersect(n$marker_genes, colnames(expr)))
    marks <- marks[lengths(marks) > 0]
    if (length(marks) == 0) return(invisible(NULL))

    st     <- gene_stats(unique(unlist(marks)), cl_ids, comp)
    scores <- sapply(marks, function(g) {
      apply(st$auc[g, , drop = FALSE], 2, max) * apply(st$det[g, , drop = FALSE], 2, max)
    })
    scores <- matrix(scores, nrow = length(cl_ids), dimnames = list(cl_ids, names(marks)))

    ord  <- t(apply(scores, 1, order, decreasing = TRUE))
    best <- colnames(scores)[ord[, 1]]
    prev <- if (length(calls) >= depth) calls[[depth]] else NULL
    calls[[depth]] <<- rbind(prev, data.frame(
      cluster         = cl_ids,
      type            = best,
      score           = scores[cbind(cl_ids, best)],
      runner_up       = if (ncol(scores) > 1) colnames(scores)[ord[, 2]] else NA_character_,
      runner_up_score = if (ncol(scores) > 1) scores[cbind(cl_ids, colnames(scores)[ord[, 2]])] else NA_real_
    ))

    for (t in unique(best)) {
      subs <- nodes[[t]]$subtypes
      if (!is.null(subs)) assign_level(subs, cl_ids[best == t], depth + 1)
    }
  }

  assign_level(hierarchy, levels(clusters), 1)

  out <- data.frame(cluster = levels(clusters))
  for (d in seq_along(calls)) {
    lv <- calls[[d]][match(out$cluster, calls[[d]]$cluster), ]
    out[[paste0("level", d)]]           <- lv$type
    out[[paste0("score", d)]]           <- lv$score
    out[[paste0("runner_up", d)]]       <- lv$runner_up
    out[[paste0("runner_up_score", d)]] <- lv$runner_up_score
  }
  lvl_cols  <- paste0("level", seq_along(calls))
  out$label <- apply(out[, lvl_cols, drop = FALSE], 1, function(v) utils::tail(v[!is.na(v)], 1))
  out$path  <- apply(out[, lvl_cols, drop = FALSE], 1, function(v) paste(v[!is.na(v)], collapse = " > "))
  out[, c("cluster", "label", "path", setdiff(names(out), c("cluster", "label", "path")))]
}
