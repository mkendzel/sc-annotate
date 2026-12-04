#' Point layer for UMAPs with hundreds of thousands of cells
#'
#' A `scattermore::geom_scattermore()` layer: points are rasterized, so large numbers
#' of cells draw in seconds.
#'
#' @param ... Passed to `geom_scattermore()` (mapping, data, colour, ...).
#' @param pointsize Point radius in pixels.
#' @param pixels Raster size per panel.
#' @return A ggplot2 layer.
#' @export
umap_points <- function(..., pointsize = 1, pixels = c(700, 700)) {
  scattermore::geom_scattermore(..., pointsize = pointsize, pixels = pixels)
}

#' Theme for UMAP panels: no axes, square panels, thin border
#'
#' @param base_size Base font size.
#' @return A ggplot2 theme.
#' @export
theme_umap <- function(base_size = 11) {
  ggplot2::theme_void(base_size = base_size) +
    ggplot2::theme(aspect.ratio     = 1,
                   panel.border     = ggplot2::element_rect(colour = "#d3d1c7", fill = NA,
                                                            linewidth = 0.3),
                   strip.text       = ggplot2::element_text(size = base_size - 1,
                                                            margin = ggplot2::margin(b = 3)),
                   plot.title       = ggplot2::element_text(size = base_size - 1),
                   legend.position  = "bottom",
                   plot.margin      = ggplot2::margin(5, 5, 5, 5))
}
