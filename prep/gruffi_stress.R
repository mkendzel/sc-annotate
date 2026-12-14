# Gruffi stress scoring (Vertesy et al. 2022, EMBO J, doi:10.15252/embj.2022111118) on the
# Harmony-integrated Seurat object. Stress GO terms: glycolytic process and response to ER stress;
# negative filter: gliogenesis. Run with the prep/renv library (start R in prep/). Dataset paths
# come from a settings file in prep/configs/.

# ==== Setup ====

# ---- Libraries ----
library(Seurat)
library(BPCells)
library(gruffi)
library(ggplot2)

# ---- Settings and helper functions ----
here::i_am("prep/gruffi_stress.R")
config_file <- here::here("prep", "configs", "msu_15929.R")
source(config_file)
invisible(lapply(list.files(here::here("R"), pattern = "\\.R$", full.names = TRUE), source))

go_terms <- data.frame(
  go_id   = c("GO:0006096", "GO:0034976", "GO:0042063"),
  go_name = c("glycolytic process", "response to endoplasmic reticulum stress", "gliogenesis"),
  role    = c("stress", "stress", "negative filter")
)
go_source <- paste("org.Hs.eg.db", packageVersion("org.Hs.eg.db"))   # GO-to-gene annotation used

dir.create(cfg$output_dir, recursive = TRUE, showWarnings = FALSE)

# Seurat AddModuleScore for one gene set (Seurat 5.5.1 AddModuleScore.Assay: seed 1, 24 expression
# bins, 100 control genes per gene) on a BPCells matrix (genes x cells), read from disk instead of
# converted to a dgCMatrix. gene_means = rowMeans of the matrix (the control-gene pool).
module_score <- function(mat, features, gene_means, nbin = 24, ctrl = 100, seed = 1) {
  set.seed(seed)
  features  <- intersect(features, rownames(mat))
  data_avg  <- gene_means[order(gene_means)]
  data_cut  <- ggplot2::cut_number(data_avg + rnorm(length(data_avg)) / 1e30, n = nbin,
                                   labels = FALSE, right = FALSE)
  names(data_cut) <- names(data_avg)
  ctrl_use <- NULL
  for (f in features) {
    ctrl_use <- c(ctrl_use, names(sample(data_cut[which(data_cut == data_cut[f])], size = ctrl,
                                         replace = FALSE)))
  }
  ctrl_use <- unique(ctrl_use)
  Matrix::colMeans(mat[features, ]) - Matrix::colMeans(mat[ctrl_use, ])
}

# ---- Input ----
obj <- load_bpcells_obj(cfg$input_file)
message(sprintf("Input: %s (%d cells x %d genes)", cfg$input_file, ncol(obj), nrow(obj)))

# ==== 1. GO term gene sets ====
# Gene symbols per GO term (including child terms) from org.Hs.eg.db, kept if in the object.

for (go in go_terms$go_id) {
  obj <- GetGOTerms(obj = obj, GO = go, data.base.access = "AnnotationDbi")
}

go_genes <- do.call(rbind, lapply(seq_len(nrow(go_terms)), function(i) {
  data.frame(go_terms[i, ], gene = obj@misc$gruffi$GO[[make.names(go_terms$go_id[i])]],
             row.names = NULL)
}))
go_genes$source <- go_source
write.csv(go_genes, file.path(cfg$output_dir, "gruffi_go_genes.csv"), row.names = FALSE)
print(table(go_genes$go_name))

# ==== 2. Granules ====
# Neighbour graph on the harmony embedding (as in 10X_flex 5_Harmony.R). Gruffi picks the clustering
# resolution giving a median of 100-200 cells per granule, then merges granules under 30 cells into
# the nearest granule on a 3D UMAP of the harmony embedding. Reloaded from gruffi_granules.qs2 when
# the file matches the object's cells.

gr_file  <- file.path(cfg$output_dir, "gruffi_granules.qs2")
gr_cache <- if (file.exists(gr_file)) qs2::qs_read(gr_file) else NULL

if (!is.null(gr_cache) && identical(gr_cache$cells, colnames(obj))) {
  message("Granules loaded from ", gr_file)
  gr_col <- gr_cache$column
  obj@meta.data[[gr_col]] <- gr_cache$granule
  obj@misc$gruffi$optimal.granule.res <- gr_col
} else {
  hm_dims <- seq_len(ncol(Embeddings(obj, "harmony")))

  message(sprintf("%s  neighbours", format(Sys.time(), "%H:%M:%S")))
  obj <- FindNeighbors(obj, reduction = "harmony", dims = hm_dims)

  message(sprintf("%s  granule resolution search", format(Sys.time(), "%H:%M:%S")))
  obj <- AutoFindGranuleResolution(obj = obj, assay = "RNA")

  if (any(table(obj@meta.data[[obj@misc$gruffi$optimal.granule.res]]) < 30)) {
    message(sprintf("%s  3D UMAP of the harmony embedding", format(Sys.time(), "%H:%M:%S")))
    obj@misc$reductions.backup$umap3d <- RunUMAP(obj, reduction = "harmony", dims = hm_dims,
                                                 n.components = 3, reduction.name = "umap3d",
                                                 reduction.key = "UMAP3D_")[["umap3d"]]
  }
  obj <- ReassignSmallClusters(obj = obj, ident = obj@misc$gruffi$optimal.granule.res,
                               reduction = "3d_umap")
  gr_col <- obj@misc$gruffi$optimal.granule.res

  qs2::qs_save(list(column = gr_col, granule = obj@meta.data[[gr_col]], cells = colnames(obj)), gr_file)
  message(sprintf("%s  granules saved to %s", format(Sys.time(), "%H:%M:%S"), gr_file))
}

gr_sizes <- table(obj@meta.data[[gr_col]])
message(sprintf("Granules (%s): %d, median %d cells (range %d-%d)", gr_col, length(gr_sizes),
                as.integer(median(gr_sizes)), min(gr_sizes), max(gr_sizes)))

# ==== 3. GO scores ====
# Per-cell score of each GO term (Seurat AddModuleScore: mean expression of the GO genes minus that
# of expression-matched control genes), over all cells jointly and host genes only, with
# module_score() (the joined matrix is too large for Seurat's in-memory copy). Granule averages by
# Gruffi from these scores (default, normalized mean). Reloaded from gruffi_scores.qs2 when the
# file matches the cells and granules.

cell_score_cols <- paste0("Score.", make.names(go_terms$go_id))
gr_score_cols   <- vapply(go_terms$go_id, ParseGruffiGranuleScoreName, character(1),
                          obj = obj, granuleRes = gr_col, USE.NAMES = FALSE)

sc_file  <- file.path(cfg$output_dir, "gruffi_scores.qs2")
sc_cache <- if (file.exists(sc_file)) qs2::qs_read(sc_file) else NULL

if (!is.null(sc_cache) && identical(sc_cache$cells, colnames(obj)) &&
    identical(sc_cache$granule_column, gr_col)) {
  message("GO scores loaded from ", sc_file)
  obj@meta.data[colnames(sc_cache$scores)] <- sc_cache$scores
} else {
  obj[["RNA"]] <- JoinLayers(obj[["RNA"]])
  host_genes <- rownames(obj)[!grepl(cfg$exclude_genes, rownames(obj))]
  mat <- LayerData(obj, assay = "RNA", layer = "data")[host_genes, colnames(obj)]

  message(sprintf("%s  gene means", format(Sys.time(), "%H:%M:%S")))
  gene_means <- Matrix::rowMeans(mat)

  for (i in seq_len(nrow(go_terms))) {
    go <- go_terms$go_id[i]
    message(sprintf("%s  scoring %s", format(Sys.time(), "%H:%M:%S"), go))
    obj[[cell_score_cols[i]]] <- module_score(mat, obj@misc$gruffi$GO[[make.names(go)]], gene_means)
    obj <- AssignGranuleAverageScoresFromGOterm(obj = obj, GO_term = go,
                                                new_GO_term_computation = FALSE, clustering = gr_col)
  }

  qs2::qs_save(list(granule_column = gr_col, cells = colnames(obj),
                    scores = obj@meta.data[c(cell_score_cols, gr_score_cols)]), sc_file)
  message(sprintf("%s  GO scores saved to %s", format(Sys.time(), "%H:%M:%S"), sc_file))
}

# ==== 4. Stressed cells ====
# Gruffi's automatic thresholds on the granule scores (fitted normal, 99th percentile). A cell is
# stressed when its granule is above the glycolysis or ER-stress threshold and not above the
# gliogenesis threshold.

obj <- FindThresholdsAuto(obj = obj, stress.ident1 = gr_score_cols[1], stress.ident2 = gr_score_cols[2],
                          notstress.ident3 = gr_score_cols[3], plot.results = FALSE)
thresholds <- setNames(c(obj@misc$gruffi$thresh.stress.ident1, obj@misc$gruffi$thresh.stress.ident2,
                         obj@misc$gruffi$thresh.notstress.ident3), go_terms$go_id)
message(sprintf("Stressed cells: %d of %d (%.1f%%)", sum(obj$is.Stressed), ncol(obj),
                100 * mean(obj$is.Stressed)))

# ---- Threshold plot: granule scores with the thresholds ----
first_cell <- !duplicated(obj@meta.data[[gr_col]])
gr_vals <- do.call(rbind, lapply(seq_len(nrow(go_terms)), function(i) {
  data.frame(go_name = go_terms$go_name[i], score = obj@meta.data[[gr_score_cols[i]]][first_cell])
}))
p <- ggplot(gr_vals, aes(score)) +
  geom_histogram(bins = 100, fill = "#9c9c9c") +
  geom_vline(data = data.frame(go_name = go_terms$go_name, t = thresholds), aes(xintercept = t),
             colour = "#f47230") +
  facet_wrap(~go_name, ncol = 1, scales = "free") +
  labs(title = sprintf("Gruffi granule scores (%d granules); line = threshold", sum(first_cell)),
       x = "Granule score (normalized mean)", y = "Granules") +
  theme_classic(base_size = 12)
ggsave(file.path(cfg$output_dir, "gruffi_thresholds.png"), p, width = 7, height = 8, dpi = 120)

# ==== 5. Output for the app ====
# stress.qs2 in the dataset folder: one row per cell in the object's cell order (same as
# app_data.qs2) with the stressed call, granule, per-cell GO scores and granule scores; plus the
# thresholds and settings.

score_keys <- c("glycolysis", "er_stress", "gliogenesis")   # same order as go_terms
stress <- data.frame(
  stressed = obj$is.Stressed,
  granule  = obj@meta.data[[gr_col]],
  setNames(obj@meta.data[cell_score_cols], paste0("score_", score_keys)),
  setNames(obj@meta.data[gr_score_cols], paste0("granule_", score_keys)),
  row.names = colnames(obj)
)

ad_file <- file.path(cfg$output_dir, "app_data.qs2")
if (file.exists(ad_file) && !identical(rownames(qs2::qs_read(ad_file)$cells), rownames(stress))) {
  stop("Cells differ from ", ad_file)
}

qs2::qs_save(list(stress = stress, thresholds = thresholds, go_terms = go_terms, go_source = go_source,
                  gruffi_version = as.character(packageVersion("gruffi")), granule_column = gr_col),
             file.path(cfg$output_dir, "stress.qs2"))
message("Saved ", file.path(cfg$output_dir, "stress.qs2"))
