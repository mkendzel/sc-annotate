# Reference cell-type labels for every cell by label transfer from the Trevino et al. 2021 human
# fetal cortex scRNA-seq reference (GEO GSE162170; post-conception weeks 16-24), host genes only.
# Writes reference_labels.qs2 to the dataset folder for the app's reference label colours.
# Settings come from the reference_labels entry of a settings file in prep/configs/. Run with the
# prep/renv library (start R in prep/).

# ==== Setup ====

# ---- Libraries ----
library(Seurat)
library(BPCells)

# ---- Settings and helper functions ----
here::i_am("prep/reference_labels.R")
config_file <- here::here("prep", "configs", "msu_15929.R")
source(config_file)
invisible(lapply(list.files(here::here("R"), pattern = "\\.R$", full.names = TRUE), source))
rl <- cfg$reference_labels

geo_url   <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE162nnn/GSE162170/suppl"
geo_files <- c(counts = "GSE162170_rna_counts.tsv.gz",          # genes (Ensembl IDs) x cells
               meta   = "GSE162170_rna_cell_metadata.txt.gz")   # seurat_clusters, DF_classification

# ---- Input ----
obj          <- load_bpcells_obj(cfg$input_file)
host_feats   <- rownames(obj)[!grepl(cfg$exclude_genes, rownames(obj))]
host_n       <- setNames(obj@meta.data[[obj@misc$normalization$library_size]], colnames(obj))
scale_factor <- obj@misc$normalization$scale_factor
message(sprintf("Input: %s (%d cells x %d host genes)", cfg$input_file, ncol(obj), length(host_feats)))

# ---- Output ----
# per-sample label transfer results and the reference are kept in reference_labels_tmp/ and
# reused when present
tmp_dir <- file.path(cfg$output_dir, "reference_labels_tmp")
dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)


# ==== 1. Reference ====
# GEO files downloaded to geo_dir when missing. Gene IDs and symbols from the probe set (one row
# per gene, symbols made unique as in Read10X_h5()), kept for host genes in the object. Counts
# read 1,000 genes at a time, keeping genes whose Ensembl ID matches a host gene; rows renamed to
# the object's gene symbols. Reference cells: clusters with a label in cluster_map, and only
# cells the authors called Singlet when singlets_only is TRUE.

ref_file <- file.path(tmp_dir, "reference.qs2")

if (file.exists(ref_file)) {
  ref <- qs2::qs_read(ref_file, nthreads = 8)
  message("Reference loaded: ", ref_file)
} else {
  dir.create(rl$geo_dir, recursive = TRUE, showWarnings = FALSE)
  options(timeout = max(3600, getOption("timeout")))
  for (f in geo_files) {
    dest <- file.path(rl$geo_dir, f)
    if (!file.exists(dest)) download.file(paste(geo_url, f, sep = "/"), dest, mode = "wb")
  }

  ps       <- read.csv(rl$probe_set, comment.char = "#")
  gene_tab <- unique(ps[, c("gene_id", "gene_name")])
  gene_tab <- data.frame(id = gene_tab$gene_id, symbol = make.unique(gene_tab$gene_name))
  gene_tab <- gene_tab[gene_tab$symbol %in% host_feats, ]
  if (anyDuplicated(gene_tab$id)) stop("An Ensembl ID maps to more than one host gene")

  cmap       <- read.csv(rl$cluster_map, na.strings = "")
  cmap       <- cmap[!is.na(cmap$label), ]
  ref_labels <- setNames(cmap$label, cmap$cluster)

  message(sprintf("%s  reading reference counts", format(Sys.time(), "%H:%M:%S")))
  con       <- gzfile(file.path(rl$geo_dir, geo_files[["counts"]]), "r")
  ref_cells <- strsplit(readLines(con, n = 1), "\t")[[1]]
  blocks    <- list()
  repeat {
    lines <- readLines(con, n = 1000)
    if (length(lines) == 0) break
    ids  <- sub("\t.*", "", lines)
    keep <- ids %in% gene_tab$id
    if (!any(keep)) next
    m <- as.matrix(data.table::fread(text = lines[keep], header = FALSE, sep = "\t")[, -1])
    if (ncol(m) != length(ref_cells)) stop("Reference count rows do not match the header")
    dimnames(m) <- list(ids[keep], NULL)
    blocks[[length(blocks) + 1]] <- Matrix::Matrix(m, sparse = TRUE)
  }
  close(con)
  counts_ref <- do.call(rbind, blocks)
  rm(blocks, m)
  rownames(counts_ref) <- gene_tab$symbol[match(rownames(counts_ref), gene_tab$id)]
  colnames(counts_ref) <- ref_cells
  message(sprintf("%s  reference counts read: %d of %d host genes matched", format(Sys.time(), "%H:%M:%S"),
                  nrow(counts_ref), length(host_feats)))

  md_ref <- read.delim(file.path(rl$geo_dir, geo_files[["meta"]]))
  rownames(md_ref) <- md_ref$Cell.ID
  if (!identical(sort(md_ref$Cell.ID), sort(ref_cells))) stop("Reference metadata and counts have different cells")

  keep_cells <- md_ref$seurat_clusters %in% names(ref_labels) &
    (!rl$singlets_only | md_ref$DF_classification == "Singlet")
  md_ref       <- md_ref[keep_cells, c("Cell.ID", "Sample.ID", "Age", "seurat_clusters", "RNA.Counts")]
  md_ref$label <- unname(ref_labels[md_ref$seurat_clusters])

  ref <- list(counts = counts_ref[, md_ref$Cell.ID], meta = md_ref)
  rm(counts_ref)
  qs2::qs_save(ref, ref_file, nthreads = 8)
  message("Reference saved: ", ref_file)
}
print(table(ref$meta$label))


# ==== 2. Label transfer ====
# Reference: log-normalized with the object's scale factor, nfeatures variable genes, PCA with
# dims PCs. Each sample is projected onto the reference PCA (FindTransferAnchors with
# reference.reduction = "pca") and labels are transferred with TransferData. Query values on the
# variable genes are log1p(counts / host counts x scale factor), as in the object.

ref_obj <- CreateSeuratObject(ref$counts, meta.data = ref$meta)
ref_obj <- NormalizeData(ref_obj, scale.factor = scale_factor, verbose = FALSE)
ref_obj <- FindVariableFeatures(ref_obj, nfeatures = rl$nfeatures, verbose = FALSE)
ref_obj <- ScaleData(ref_obj, verbose = FALSE)
ref_obj <- RunPCA(ref_obj, npcs = rl$dims, verbose = FALSE)
var_feats <- VariableFeatures(ref_obj)

samples <- sub("^counts\\.", "", Layers(obj, search = "^counts\\."))

for (s in samples) {
  out <- file.path(tmp_dir, paste0(s, ".qs2"))
  if (file.exists(out)) next
  t0 <- Sys.time()

  cnt_bp <- LayerData(obj, layer = paste0("counts.", s))[var_feats, ]
  cells  <- colnames(cnt_bp)
  q <- CreateSeuratObject(as(cnt_bp, "dgCMatrix"))
  LayerData(q, layer = "data") <- as(log1p(multiply_cols(convert_matrix_type(cnt_bp, "double"),
                                                         scale_factor / host_n[cells])), "dgCMatrix")

  anchors <- FindTransferAnchors(reference = ref_obj, query = q, normalization.method = "LogNormalize",
                                 reference.reduction = "pca", dims = seq_len(rl$dims), features = var_feats,
                                 verbose = FALSE)
  pred <- TransferData(anchorset = anchors, refdata = ref_obj$label, dims = seq_len(rl$dims), verbose = FALSE)
  pred <- data.frame(cell = rownames(pred), sample = s, pred, check.names = FALSE, row.names = NULL)
  qs2::qs_save(pred, out)
  message(sprintf("%s  %s: %d cells mapped (%.1f min)", format(Sys.time(), "%H:%M:%S"), s, length(cells),
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  rm(q, anchors, pred, cnt_bp)
  invisible(gc())
}


# ==== 3. Output for the app ====
# reference_labels.qs2 in the dataset folder: reference name, one row per cell in the object's
# cell order (same as app_data.qs2) with the predicted label and its score, and the settings.

pred_all <- do.call(rbind, lapply(file.path(tmp_dir, paste0(samples, ".qs2")), qs2::qs_read))
pred_all <- pred_all[match(colnames(obj), pred_all$cell), ]
if (anyNA(pred_all$cell)) stop("Some cells in the object have no prediction")

labels <- data.frame(label = pred_all$predicted.id, score = pred_all$prediction.score.max,
                     row.names = colnames(obj))

ad_file <- file.path(cfg$output_dir, "app_data.qs2")
if (file.exists(ad_file) && !identical(rownames(qs2::qs_read(ad_file)$cells), rownames(labels))) {
  stop("Cells differ from ", ad_file)
}

settings <- list(geo = "GSE162170", cluster_map = basename(rl$cluster_map), probe_set = basename(rl$probe_set),
                 singlets_only = rl$singlets_only, nfeatures = rl$nfeatures, dims = rl$dims,
                 seurat_version = as.character(packageVersion("Seurat")))
qs2::qs_save(list(reference = rl$name, labels = labels, settings = settings),
             file.path(cfg$output_dir, "reference_labels.qs2"))
message("Saved ", file.path(cfg$output_dir, "reference_labels.qs2"))
print(data.frame(cells = as.vector(table(labels$label)),
                 median_score = round(as.vector(tapply(labels$score, labels$label, median)), 2),
                 row.names = names(table(labels$label))))
