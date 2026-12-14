# Builds the data folder the app reads from a Harmony-integrated Seurat object:
# app_data.qs2 (cells, clusters, markers, draft labels, cluster summaries) and genes/ (counts,
# one qs2 file per gene). Dataset paths and column names come from a settings file in
# prep/configs/.

# ==== Setup ====

# ---- Libraries ----
library(Seurat)
library(BPCells)

# ---- Settings and helper functions ----
here::i_am("prep/prepare_app_data.R")
config_file <- here::here("prep", "configs", "msu_15929.R")
source(config_file)
invisible(lapply(list.files(here::here("R"), pattern = "\\.R$", full.names = TRUE), source))

# ---- Input ----
obj <- load_bpcells_obj(cfg$input_file)
md  <- obj@meta.data
message(sprintf("Input: %s (%d cells x %d genes)", cfg$input_file, ncol(obj), nrow(obj)))

# ---- Check settings against the object ----
meta_cols <- unlist(cfg[c("sample_col", "donor_col", "strain_col", "time_col", "wnv_status_col",
                          "doublet_col", "mito_col")])
missing_cols <- setdiff(meta_cols, colnames(md))
if (length(missing_cols) > 0) stop("Not in the object's metadata: ", paste(missing_cols, collapse = ", "))
if (!cfg$umap %in% Reductions(obj)) stop("Reduction '", cfg$umap, "' is not in the object")
for (f in c(cfg$reference_yaml, cfg$marker_panel)) if (!file.exists(f)) stop("Missing ", f)

res_cols <- grep(cfg$cluster_cols, colnames(md), value = TRUE)
if (length(res_cols) == 0) stop("No metadata columns match ", cfg$cluster_cols)
res_vals <- as.numeric(sub(cfg$cluster_cols, "", res_cols))
res_cols <- res_cols[order(res_vals)]
res_vals <- sort(res_vals)
if (!is.null(cfg$default_res) && !cfg$default_res %in% res_vals) {
  stop("default_res ", cfg$default_res, " is not one of the resolutions: ", paste(res_vals, collapse = ", "))
}

# ---- Genes and normalization ----
# library size column and scale factor as stored by the Harmony step
host_feats   <- rownames(obj)[!grepl(cfg$exclude_genes, rownames(obj))]
host_n       <- md[[obj@misc$normalization$library_size]]
scale_factor <- obj@misc$normalization$scale_factor
message(sprintf("Host genes: %d; excluded: %d; resolutions: %s",
                length(host_feats), nrow(obj) - length(host_feats), paste(res_vals, collapse = ", ")))

# ---- Output folder ----
dir.create(cfg$output_dir, recursive = TRUE, showWarnings = FALSE)


# ==== Per-gene files ====
# genes/<number>.qs2 for every gene, all cells: list(gap, x), where cumsum(gap) gives the
# positions in the cell table of the cells with counts > 0 and x gives their counts. Files are
# numbered because Mac and Windows file names ignore case. Written to genes_tmp/ and renamed
# when complete; an existing genes/ folder with one file per gene is kept.

all_genes  <- rownames(obj)
gene_files <- data.frame(gene = all_genes, file = sprintf("%05d.qs2", seq_along(all_genes)))
gene_dir   <- file.path(cfg$output_dir, "genes")

if (dir.exists(gene_dir) && setequal(list.files(gene_dir), gene_files$file)) {
  message("Per-gene files found: ", gene_dir)
} else {
  if (dir.exists(gene_dir)) stop(gene_dir, " is incomplete; delete it to rewrite")

  # ---- Gene-ordered counts ----
  # counts stored gene by gene, so a block of genes is read without scanning every cell
  scratch_dir <- NULL
  if (!is.null(cfg$gene_ordered_counts)) {
    counts_gene <- open_matrix_dir(cfg$gene_ordered_counts)
  } else {
    counts_all <- do.call(cbind, lapply(Layers(obj, search = "^counts\\."), function(l) {
      LayerData(obj, layer = l)
    }))
    scratch_dir <- file.path(cfg$output_dir, "counts_by_gene_scratch")
    unlink(scratch_dir, recursive = TRUE)
    dir.create(file.path(scratch_dir, "sort"), recursive = TRUE)
    message(sprintf("%s  writing gene-ordered counts", format(Sys.time(), "%H:%M:%S")))
    counts_gene <- transpose_storage_order(counts_all, outdir = file.path(scratch_dir, "counts"),
                                           tmpdir = file.path(scratch_dir, "sort"))
    rm(counts_all)
  }
  if (storage_order(counts_gene) != "row") stop("Gene-ordered counts are not stored gene by gene")
  if (!identical(rownames(counts_gene), all_genes) || !identical(colnames(counts_gene), rownames(md))) {
    stop("Gene-ordered counts do not match the object's genes and cells")
  }

  # ---- Write one file per gene ----
  tmp_dir <- paste0(gene_dir, "_tmp")
  unlink(tmp_dir, recursive = TRUE)
  dir.create(tmp_dir)
  block <- 500
  total <- 0
  t0    <- Sys.time()
  for (s in seq(1, length(all_genes), by = block)) {
    idx <- s:min(s + block - 1, length(all_genes))
    blk <- as(t(counts_gene[idx, ]), "dgCMatrix")   # cells x genes
    for (j in seq_along(idx)) {
      rng <- seq.int(blk@p[j] + 1, length.out = blk@p[j + 1] - blk@p[j])
      i   <- blk@i[rng] + 1L
      qs2::qs_save(list(gap = diff(c(0L, i)), x = as.integer(blk@x[rng])),
                   file.path(tmp_dir, gene_files$file[idx[j]]), nthreads = 1)
      total <- total + sum(blk@x[rng])
    }
    message(sprintf("%s  %d / %d genes", format(Sys.time(), "%H:%M:%S"), max(idx), length(all_genes)))
  }
  rm(blk)
  if (total != sum(md$nCount_RNA)) stop("Total counts in the per-gene files differ from the object")
  if (!file.rename(tmp_dir, gene_dir)) stop("Could not rename ", tmp_dir)
  if (!is.null(scratch_dir)) {
    invisible(gc())   # closes the scratch files so the folder can be deleted
    unlink(scratch_dir, recursive = TRUE)
  }
  message(sprintf("Per-gene files written in %.1f min: %s",
                  as.numeric(difftime(Sys.time(), t0, units = "mins")), gene_dir))
}


# ==== Cluster markers ====
# Each cluster vs all other cells at every resolution: Wilcoxon rank-sum test on counts / host
# counts x scale factor, host genes only. avg_log2FC = log2(mean + 1) of the cluster minus that
# of the other cells, as in Seurat FindMarkers; p_val_adj = Bonferroni over the host genes;
# pct_in / pct_out = share of cells with counts > 0 in the cluster / in the other cells.
# Tables in cfg$markers_from are reused for resolutions whose cluster sizes match; the others are
# computed from the gene-ordered counts. Saved to markers.qs2, one full table per resolution.

prev_markers <- if (!is.null(cfg$markers_from) && file.exists(cfg$markers_from)) {
  qs2::qs_read(cfg$markers_from, nthreads = 8)
} else {
  list()
}
markers   <- list()
norm_gene <- NULL

for (i in seq_along(res_vals)) {
  key    <- as.character(res_vals[i])
  groups <- md[[res_cols[i]]]
  sizes  <- as.integer(table(groups))

  if (!is.null(prev_markers[[key]]) && identical(prev_markers[[key]]$sizes, sizes)) {
    markers[[key]] <- prev_markers[[key]]$table
    message("Markers at resolution ", key, " reused from ", cfg$markers_from)
    next
  }

  if (is.null(norm_gene)) {
    if (is.null(cfg$gene_ordered_counts)) stop("Computing markers needs gene_ordered_counts in the settings file")
    counts_gene <- open_matrix_dir(cfg$gene_ordered_counts)
    norm_gene   <- multiply_cols(convert_matrix_type(counts_gene[host_feats, ], "double"), scale_factor / host_n)
  }
  t0 <- Sys.time()
  message(sprintf("%s  markers at resolution %s (%d clusters)", format(t0, "%H:%M:%S"), key, nlevels(groups)))
  mf <- marker_features(norm_gene, groups)
  nz <- pseudobulk_matrix(counts_gene[host_feats, ], groups, method = "nonzeros")

  k_idx  <- match(mf$foreground, levels(groups))
  nz_in  <- nz[cbind(match(mf$feature, rownames(nz)), k_idx)]
  nz_all <- rowSums(nz)[mf$feature]
  markers[[key]] <- data.frame(
    cluster    = factor(mf$foreground, levels = levels(groups)),
    gene       = mf$feature,
    avg_log2FC = log2(mf$foreground_mean + 1) - log2(mf$background_mean + 1),
    pct_in     = nz_in / sizes[k_idx],
    pct_out    = (nz_all - nz_in) / (length(groups) - sizes[k_idx]),
    p_val      = mf$p_val_raw,
    p_val_adj  = pmin(1, mf$p_val_raw * length(host_feats))
  )
  message(sprintf("%s  markers at resolution %s done (%.1f min)", format(Sys.time(), "%H:%M:%S"), key,
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
rm(prev_markers)
if (!all(unique(unlist(lapply(markers, `[[`, "gene"))) %in% host_feats)) {
  stop("Marker tables contain genes that are not host genes")
}
qs2::qs_save(markers, file.path(cfg$output_dir, "markers.qs2"), nthreads = 8)
message("Markers saved: ", file.path(cfg$output_dir, "markers.qs2"))
rm(markers)


# ==== Draft labels from the HNOCA marker hierarchy ====
# snapseed_annotate() per resolution on the reference marker genes (counts / host counts x
# scale_factor, read from the per-gene files). One row per cluster: deepest label, path through
# the hierarchy and, per level, the label, its score (max AUROC x max detection rate), the
# runner-up and its score. Skipped when cfg$reference_yaml is NULL.

hnoca_calls <- hierarchy <- hn_genes <- NULL
if (!is.null(cfg$reference_yaml)) {
  hierarchy <- yaml::read_yaml(cfg$reference_yaml)
  walk_markers <- function(n) {
    unlist(lapply(n, function(x) c(x$marker_genes, if (!is.null(x$subtypes)) walk_markers(x$subtypes))))
  }
  hn_genes <- intersect(unique(walk_markers(hierarchy)), host_feats)
  message(sprintf("Reference marker genes in the dataset: %d", length(hn_genes)))

  # cells x marker genes, normalized expression
  hn_cols <- lapply(hn_genes, function(g) {
    f <- qs2::qs_read(file.path(gene_dir, gene_files$file[match(g, gene_files$gene)]), nthreads = 1)
    i <- cumsum(f$gap)
    list(i = i, x = f$x * scale_factor / host_n[i])
  })
  hn_expr <- Matrix::sparseMatrix(i = unlist(lapply(hn_cols, `[[`, "i")),
                                  j = rep(seq_along(hn_cols), vapply(hn_cols, function(v) length(v$i), 1L)),
                                  x = unlist(lapply(hn_cols, `[[`, "x")),
                                  dims = c(nrow(md), length(hn_genes)), dimnames = list(NULL, hn_genes))
  rm(hn_cols)

  hnoca_calls <- list()
  for (i in seq_along(res_vals)) {
    key <- as.character(res_vals[i])
    t0  <- Sys.time()
    hnoca_calls[[key]] <- snapseed_annotate(hn_expr, md[[res_cols[i]]], hierarchy)
    message(sprintf("%s  draft labels at resolution %s (%.1f min)", format(Sys.time(), "%H:%M:%S"), key,
                    as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  rm(hn_expr)
}


# ==== Cell table and app data ====
# One row per cell in the object's cell order: UMAP position, sample information, QC values and
# the cluster at every resolution. Saved to app_data.qs2 with the resolutions, host genes,
# scale factor, starter marker panel, per-gene file table and draft labels.

umap <- Embeddings(obj, cfg$umap)
if (!identical(rownames(umap), rownames(md))) stop("UMAP cells are not in the object's cell order")
strain <- md[[cfg$strain_col]]

cells <- data.frame(
  x           = umap[, 1],
  y           = umap[, 2],
  sample      = md[[cfg$sample_col]],
  donor       = md[[cfg$donor_col]],
  strain      = strain,
  condition   = factor(ifelse(strain == "Mock", "Mock", paste(strain, md[[cfg$time_col]], "h")),
                       levels = c("Mock", paste("ROV", c(12, 24, 48), "h"), paste("TX", c(12, 24, 48), "h"))),
  wnv_status  = factor(md[[cfg$wnv_status_col]], levels = c("mock", "bystander", "infected")),
  doublet     = md[[cfg$doublet_col]],
  host_counts = host_n,
  genes       = md$nFeature_RNA,
  mito        = md[[cfg$mito_col]],
  md[, res_cols],
  row.names   = rownames(md)
)
if (anyNA(cells$condition))  stop("Some cells have a strain / time not in the condition levels")
if (anyNA(cells$wnv_status)) stop("Some cells have a WNV status other than mock / bystander / infected")

panel <- read.csv(cfg$marker_panel)
bad_types <- setdiff(cfg$panel_default, panel$cell_type)
if (length(bad_types) > 0) stop("panel_default types not in the marker panel: ", paste(bad_types, collapse = ", "))

app_data <- list(
  format_version = 1L,
  dataset        = cfg$dataset,
  cells          = cells,
  res_vals       = res_vals,
  res_cols       = res_cols,
  default_res    = cfg$default_res,
  genes          = host_feats,
  scale_factor   = scale_factor,
  panel          = panel,
  panel_default  = cfg$panel_default,
  gene_dir       = "genes",
  gene_files     = gene_files,
  markers_file   = "markers.qs2",
  hnoca          = hnoca_calls,
  hnoca_hierarchy = hierarchy,
  hnoca_genes    = hn_genes,
  settings       = list(input = cfg$input_file, exclude_genes = cfg$exclude_genes)
)
app_file <- file.path(cfg$output_dir, "app_data.qs2")
qs2::qs_save(app_data, app_file, nthreads = 8)
message("App data saved: ", app_file)
