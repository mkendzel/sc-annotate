#' Load a Seurat object whose counts are BPCells folders
#'
#' Reads the object from `file`, points each `counts.<sample>` layer at
#' `<counts_dir>/<sample>` and rebuilds each `data.<sample>` layer as
#' log1p(counts / library size * scale factor), using the metadata column and scale factor
#' stored in `obj@misc$normalization`. The object file and its counts folder can be moved or
#' copied together.
#'
#' @param file Path to the .qs2 object.
#' @param counts_dir Folder with one BPCells folder per sample; default `counts/` next to `file`.
#' @param nthreads Threads for qs2.
#' @return Seurat object.
#' @examples
#' \dontrun{
#' obj <- load_bpcells_obj("analysis/msu_15929/data/intermediate/5_harmony/v02_res0.8/harmony_object.qs2")
#' }
#' @export
load_bpcells_obj <- function(file, counts_dir = file.path(dirname(file), "counts"), nthreads = 8) {
  obj   <- qs2::qs_read(file, nthreads = nthreads)
  norm  <- obj@misc$normalization
  assay <- SeuratObject::DefaultAssay(obj)
  if (is.null(norm)) stop("obj@misc$normalization is missing; cannot rebuild the data layers")

  for (layer in SeuratObject::Layers(obj, search = "^counts\\.")) {
    nm     <- sub("^counts\\.", "", layer)
    counts <- BPCells::open_matrix_dir(file.path(counts_dir, nm))
    SeuratObject::LayerData(obj, assay = assay, layer = layer) <- counts

    lib <- obj@meta.data[colnames(counts), norm$library_size]
    SeuratObject::LayerData(obj, assay = assay, layer = paste0("data.", nm)) <-
      log1p(BPCells::multiply_cols(BPCells::convert_matrix_type(counts, "double"),
                                   norm$scale_factor / lib))
  }
  obj
}
