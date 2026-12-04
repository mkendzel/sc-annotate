# Marker genes, draft cell-type labels and data for the marker explorer app, at every Leiden
# resolution of the Harmony clusters. Host genes only; WNV probes are left out.
# Part 1 writes a gene-ordered copy of the counts, so one gene can be read without scanning
# every cell.
# Part 2 finds marker genes for every cluster (Wilcoxon rank-sum test, all cells).
# Part 3 gives every cluster a draft label from the Human Neural Organoid Cell Atlas (HNOCA)
# marker hierarchy, with the snapseed method.
# Part 4 saves the data the marker explorer app reads.
# Reads data/intermediate/5_harmony/<folder>/harmony_object.qs2.
# Writes results/6_annotation/ and data/intermediate/6_annotation/<folder>/.

# ==== Setup ====

# ---- Libraries ----
library(Seurat)
library(BPCells)

# ---- Load helper functions + project config ----
invisible(lapply(list.files(here::here("R"), full.names = TRUE, pattern = "\\.R$"), source))
source(here::here("analysis/msu_15929/scripts/0_config.R"))

# ---- Settings ----
hm_folder   <- "v02_res0.8"   # 5_harmony folder used as input
wnv_pattern <- "^WNV"         # WNV probes: left out of marker tests and draft labels
min_pct     <- 0.10           # marker tables: min share of cluster cells with counts > 0
min_log2fc  <- 0.25           # marker tables: min avg_log2FC
max_p_adj   <- 0.05           # marker tables: max Bonferroni-adjusted p-value
top_n       <- 50             # marker tables: markers kept per cluster
hnoca_yaml  <- file.path(PROJ, "data", "references", "hnoca", "Data_S1_snapseed_markers.yaml")
panel_csv   <- file.path(PROJ, "data", "references", "marker_panels", "organoid_starter.csv")

# ---- Input ----
hm_dir <- file.path(dir_int, "5_harmony", hm_folder)
obj    <- load_bpcells_obj(file.path(hm_dir, "harmony_object.qs2"))
message("Input: ", hm_dir)

res_cols <- grep("^RNA_snn_res\\.", colnames(obj@meta.data), value = TRUE)
res_vals <- as.numeric(sub("^RNA_snn_res\\.", "", res_cols))
res_cols <- res_cols[order(res_vals)]
res_vals <- sort(res_vals)

host_feats   <- rownames(obj)[!grepl(wnv_pattern, rownames(obj))]
host_n       <- obj@meta.data$wnv_host_counts
scale_factor <- obj@misc$normalization$scale_factor

# ---- Output folders ----
# named after the 5_harmony folder, e.g. data/intermediate/6_annotation/v02_res0.8/
an_dir     <- ensure_dir(dir_int, "6_annotation", hm_folder)
dir_an_res <- ensure_dir(dir_res, "6_annotation")


# ==== Part 1: Gene-ordered counts ====
# All samples' counts in one matrix stored gene by gene (BPCells row-major order), in the
# object's cell order. Written to counts_by_gene_tmp/ and renamed when complete; an existing
# copy is used when its genes and cells match the object.

gene_dir   <- file.path(an_dir, "counts_by_gene")
counts_all <- do.call(cbind, lapply(Layers(obj, search = "^counts\\."), function(l) {
  LayerData(obj, layer = l)
}))
if (!identical(colnames(counts_all), colnames(obj))) stop("Counts layers are not in the object's cell order")

if (dir.exists(gene_dir)) {
  counts_gene <- open_matrix_dir(gene_dir)
  if (!identical(dimnames(counts_gene), dimnames(counts_all))) {
    stop(gene_dir, " does not match the object's genes and cells; delete it to rewrite")
  }
  message("Gene-ordered counts found: ", gene_dir)
} else {
  message(sprintf("%s  writing gene-ordered counts", format(Sys.time(), "%H:%M:%S")))
  tmp_dir  <- paste0(gene_dir, "_tmp")
  sort_dir <- file.path(an_dir, "transpose_scratch")
  unlink(c(tmp_dir, sort_dir), recursive = TRUE)
  dir.create(sort_dir)
  transpose_storage_order(counts_all, outdir = tmp_dir, tmpdir = sort_dir)
  invisible(gc())   # closes the written files so the folder can be renamed
  unlink(sort_dir, recursive = TRUE)
  if (!file.rename(tmp_dir, gene_dir)) stop("Could not rename ", tmp_dir)
  counts_gene <- open_matrix_dir(gene_dir)

  # total counts must match the object
  if (sum(rowSums(counts_gene)) != sum(obj@meta.data$nCount_RNA)) {
    stop("Total counts in ", gene_dir, " differ from the object")
  }
  message(sprintf("%s  gene-ordered counts written: %s", format(Sys.time(), "%H:%M:%S"), gene_dir))
}
if (storage_order(counts_gene) != "row") stop(gene_dir, " is not stored gene by gene")
rm(counts_all)

# counts / host counts x scale_factor for the host genes, computed from disk when read
norm_gene <- multiply_cols(convert_matrix_type(counts_gene[host_feats, ], "double"),
                           scale_factor / host_n)


# ==== Part 2: Marker genes per cluster ====
# Each cluster vs all other cells, Wilcoxon rank-sum test on counts / host counts x scale_factor
# (the ranks, and so the p-values, are the same as on the log-normalized data).
# avg_log2FC = log2(mean + 1) of the cluster minus that of the other cells, as in Seurat
# FindMarkers; p_val_adj = Bonferroni over the host genes; pct_in / pct_out = share of cells
# with counts > 0 in the cluster / in the other cells.
# Full tables, one per resolution, are saved to markers_all.qs2 and reused when the cluster
# sizes are unchanged; markers passing min_pct, min_log2fc and max_p_adj, top_n per cluster by
# avg_log2FC, go to results/6_annotation/markers_res<r>.csv.

markers_file <- file.path(an_dir, "markers_all.qs2")
markers_all  <- if (file.exists(markers_file)) qs2::qs_read(markers_file, nthreads = 8) else list()

for (i in seq_along(res_vals)) {
  key    <- as.character(res_vals[i])
  groups <- obj@meta.data[[res_cols[i]]]
  sizes  <- as.integer(table(groups))

  if (!is.null(markers_all[[key]]) && identical(markers_all[[key]]$sizes, sizes)) {
    message("Markers at resolution ", key, " loaded from ", markers_file)
  } else {
    t0 <- Sys.time()
    message(sprintf("%s  markers at resolution %s (%d clusters)", format(t0, "%H:%M:%S"), key,
                    nlevels(groups)))
    mf <- marker_features(norm_gene, groups)
    nz <- pseudobulk_matrix(counts_gene[host_feats, ], groups, method = "nonzeros")

    k_idx <- match(mf$foreground, levels(groups))
    nz_in <- nz[cbind(match(mf$feature, rownames(nz)), k_idx)]
    nz_all <- rowSums(nz)[mf$feature]
    tab <- data.frame(
      cluster    = factor(mf$foreground, levels = levels(groups)),
      gene       = mf$feature,
      avg_log2FC = log2(mf$foreground_mean + 1) - log2(mf$background_mean + 1),
      pct_in     = nz_in / sizes[k_idx],
      pct_out    = (nz_all - nz_in) / (length(groups) - sizes[k_idx]),
      p_val      = mf$p_val_raw,
      p_val_adj  = pmin(1, mf$p_val_raw * length(host_feats))
    )
    markers_all[[key]] <- list(table = tab, sizes = sizes)
    qs2::qs_save(markers_all, markers_file, nthreads = 8)
    message(sprintf("%s  markers at resolution %s done (%.1f min)", format(Sys.time(), "%H:%M:%S"),
                    key, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }

  tab <- markers_all[[key]]$table
  top <- tab[tab$pct_in >= min_pct & tab$avg_log2FC >= min_log2fc & tab$p_val_adj <= max_p_adj, ]
  top <- top[order(top$cluster, -top$avg_log2FC), ]
  top <- do.call(rbind, lapply(split(top, top$cluster), head, n = top_n))
  rownames(top) <- NULL
  write.csv(top, file.path(dir_an_res, sprintf("markers_res%s.csv", key)), row.names = FALSE)
}


# ==== Part 3: Draft labels from the HNOCA marker hierarchy ====
# snapseed_annotate() per resolution on the HNOCA marker genes (counts / host counts x
# scale_factor). One row per cluster: deepest label, path through the hierarchy, and per level
# the label, its score (max AUROC x max detection rate), the runner-up and its score.

hierarchy <- yaml::read_yaml(hnoca_yaml)
walk_markers <- function(n) {
  unlist(lapply(n, function(x) c(x$marker_genes, if (!is.null(x$subtypes)) walk_markers(x$subtypes))))
}
hn_genes <- intersect(unique(walk_markers(hierarchy)), host_feats)
message(sprintf("HNOCA marker genes in the panel: %d", length(hn_genes)))

hn_expr <- Matrix::t(as(multiply_cols(convert_matrix_type(counts_gene[hn_genes, ], "double"),
                                      scale_factor / host_n), "dgCMatrix"))

hnoca_calls <- list()
for (i in seq_along(res_vals)) {
  key <- as.character(res_vals[i])
  hnoca_calls[[key]] <- snapseed_annotate(hn_expr, obj@meta.data[[res_cols[i]]], hierarchy)
  write.csv(hnoca_calls[[key]], file.path(dir_an_res, sprintf("hnoca_labels_res%s.csv", key)),
            row.names = FALSE)
}
rm(hn_expr)

print(knitr::kable(hnoca_calls[["0.4"]][, c("cluster", "label", "score1", "runner_up1")],
                   format = "markdown", digits = 2))


# ==== Part 4: Data for the marker explorer ====
# Cell table (UMAP, labels, QC, clusters at every resolution), per-cluster summaries, marker
# tables, draft labels and the starter marker panel. The app reads expression for any gene
# from counts_by_gene/.

md <- obj@meta.data
cells <- data.frame(
  x           = Embeddings(obj, "umap")[, 1],
  y           = Embeddings(obj, "umap")[, 2],
  sample      = md$sample_id,
  donor       = md$donor,
  strain      = md$strain,
  condition   = factor(ifelse(md$strain == "Mock", "Mock", paste(md$strain, md$time_h, "h")),
                       levels = c("Mock", paste("ROV", c(12, 24, 48), "h"), paste("TX", c(12, 24, 48), "h"))),
  wnv_status  = factor(md$wnv_status, levels = c("mock", "bystander", "infected")),
  doublet     = md$df_doublet,
  host_counts = host_n,
  genes       = md$nFeature_RNA,
  mito        = md$percent.mt,
  md[, res_cols],
  row.names   = rownames(md)
)

summaries <- lapply(setNames(res_cols, as.character(res_vals)), function(rc) {
  do.call(rbind, lapply(split(cells, cells[[rc]]), function(d) {
    data.frame(cluster            = as.character(d[[rc]][1]),
               cells              = nrow(d),
               pct_D1             = 100 * mean(d$donor == "D1"),
               pct_D2             = 100 * mean(d$donor == "D2"),
               pct_D3             = 100 * mean(d$donor == "D3"),
               pct_doublet        = 100 * mean(d$doublet),
               pct_infected       = 100 * mean(d$wnv_status == "infected"),
               median_host_counts = median(d$host_counts),
               median_genes       = median(d$genes),
               median_mito        = median(d$mito))
  }))
})

app_data <- list(
  cells        = cells,
  res_vals     = res_vals,
  res_cols     = res_cols,
  genes        = host_feats,
  scale_factor = scale_factor,
  summaries    = summaries,
  markers      = lapply(markers_all, `[[`, "table"),
  hnoca        = hnoca_calls,
  panel        = read.csv(panel_csv),
  gene_dir     = "counts_by_gene",
  settings     = list(min_pct = min_pct, min_log2fc = min_log2fc, max_p_adj = max_p_adj,
                      hnoca_yaml = basename(hnoca_yaml), input = file.path("5_harmony", hm_folder))
)
qs2::qs_save(app_data, file.path(an_dir, "app_data.qs2"), nthreads = 8)
message("App data saved: ", file.path(an_dir, "app_data.qs2"))

# ---- Document the folder ----
an_notes <- sprintf(
  paste("Marker explorer data for 5_harmony/%s: counts_by_gene/ = all counts stored gene by gene",
        "(BPCells row-major, object cell order); markers_all.qs2 = Wilcoxon tables per resolution",
        "(%s; host genes, counts / host counts x %g); app_data.qs2 = cells, summaries, markers,",
        "HNOCA snapseed labels (%s) and starter marker panel."),
  hm_folder, paste(res_vals, collapse = ", "), scale_factor, basename(hnoca_yaml)
)
write_sample_dir_md(an_dir, paste("Annotation data:", hm_folder), notes = an_notes,
                    script = file.path(dir_scripts, "6_Annotation.R"),
                    files = "counts_by_gene/, markers_all.qs2, app_data.qs2")
