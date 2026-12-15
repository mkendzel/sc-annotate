# sc-annotate: cluster QC and cell-type annotation of Harmony-integrated scRNA-seq clusters.
# A dataset is a folder with an app_data.qs2 written by prep/prepare_app_data.R, chosen on the
# Data page (folders in data/ next to the app folder are offered first). Cluster marks, notes and
# cell-type labels are kept in memory while the app is open and are written only by the Export
# results button, as one CSV; a CSV exported before can be loaded on the Data page.
# Run: double-click a Start sc-annotate launcher, or from the repository folder
# shiny::runApp("app", launch.browser = TRUE)

library(shiny)
library(bslib)
library(ggplot2)

source(file.path("..", "R", "plot_umap.R"))
source(file.path("..", "R", "snapseed_annotate.R"))

# ---- Settings ----
data_root      <- getOption("scannotate.data_root", normalizePath(file.path("..", "data"), mustWork = FALSE))
format_version <- 1L     # app_data.qs2 format this app reads
min_piece      <- 0.01   # split view: pieces with fewer than this share of the cluster's cells are not shown

mark_cols    <- c("None" = "#257de0", "Needs Removed" = "#f47230", "Investigate Further" = "#8e5bd6")
wnv_cols     <- c(mock = "#d9d9d9", bystander = "#9dc8f7", infected = "#0e3d7e")
expr_cols    <- c("#e3e3e3", "#9dc8f7", "#338ced", "#1b64be", "#0e3d7e")
metric_title <- c(doublet = "Doublets", mito = "% mito", infected = "% infected (WNV samples)",
                  counts = "Counts per cell", stressed = "% stressed (Gruffi)",
                  condition = "Share of cells by condition")
no_stress_msg <- "This dataset has no stress results (stress.qs2)."
no_ref_msg    <- "This dataset has no reference labels (reference_labels.qs2)."
color_choices <- c("Cluster" = "cluster", "Your labels" = "labels", "HNOCA draft label" = "hnoca",
                   "Donor" = "donor", "Condition" = "condition", "WNV status" = "wnv_status",
                   "Doublet flag" = "doublet", "QC marks" = "marks")
below_choices <- c("Gene expression" = "gene", "Donor" = "donor", "Condition" = "condition",
                   "WNV status" = "wnv_status", "Doublets" = "doublet", "% stressed" = "stressed",
                   "% mito" = "mito", "Counts per cell" = "counts")
donor_cols   <- c("#257de0", "#f47230", "#00b894")
cond_cols    <- c("Mock" = "#9c9c9c", "ROV 12 h" = "#f8b48c", "ROV 24 h" = "#f47230", "ROV 48 h" = "#b5470f",
                  "TX 12 h" = "#9dc8f7", "TX 24 h" = "#257de0", "TX 48 h" = "#0e3d7e")
mark_umap_cols <- c("None" = "#e3e3e3", "Needs Removed" = "#f47230", "Investigate Further" = "#8e5bd6")

# ---- Helpers ----
# dataset folders in data_root that hold app_data.qs2 (full paths)
find_datasets <- function() {
  d <- list.dirs(data_root, recursive = FALSE)
  d[file.exists(file.path(d, "app_data.qs2"))]
}

# top levels of the folder and save browsers: every drive (Windows) or the whole computer (Mac,
# including external drives under /Volumes)
folder_roots <- function() {
  if (.Platform$OS.type == "windows") {
    drives <- paste0(LETTERS, ":/")
    drives <- drives[dir.exists(drives)]
    setNames(drives, paste("Drive", substr(drives, 1, 2)))
  } else {
    c(Computer = "/")
  }
}

# dataset name safe for a file name on Mac and Windows
safe_name <- function(x) gsub("[^A-Za-z0-9_-]+", "_", x)

# annotations sent in the data folder: the last CSV by name with "annotations" in its name, in the
# form fileInput gives; NULL if there is none
folder_results <- function(folder) {
  f <- sort(list.files(folder, pattern = "annotations.*\\.csv$", ignore.case = TRUE, full.names = TRUE))
  if (length(f) == 0) return(NULL)
  f <- utils::tail(f, 1)
  list(name = basename(f), datapath = f, in_folder = TRUE)
}

# per cluster: cells, % doublets, median % mito, % infected among cells from WNV samples
cluster_qc <- function(cells, cl) {
  wnv <- cells$strain != "Mock"
  data.frame(
    cluster      = levels(cl),
    cells        = as.vector(table(cl)),
    pct_doublet  = 100 * as.vector(tapply(cells$doublet, cl, mean)),
    median_mito  = as.vector(tapply(cells$mito, cl, median)),
    pct_infected = 100 * as.vector(tapply(cells$wnv_status[wnv] == "infected", cl[wnv], mean))
  )
}

# cells of one cluster (in_par) by cluster at a finer resolution (fine); pieces = finer clusters
# holding at least min_piece of the cluster's cells
split_pieces <- function(fine, in_par) {
  fine_all <- droplevels(fine[in_par])
  n_in     <- as.vector(table(fine_all))
  keep     <- n_in >= max(1, min_piece * sum(in_par))
  list(in_par   = in_par,
       fine_all = fine_all,
       pieces   = levels(fine_all)[keep],
       n_in     = n_in[keep],
       n_hidden = sum(n_in[!keep]))
}

# UMAP window around a set of cells: 0.5-99.5% quantiles plus 10% padding
zoom_window <- function(x, y) {
  xr  <- stats::quantile(x, c(0.005, 0.995), names = FALSE)
  yr  <- stats::quantile(y, c(0.005, 0.995), names = FALSE)
  pad <- 0.1 * max(diff(xr), diff(yr))
  list(x = xr + c(-pad, pad), y = yr + c(-pad, pad))
}

# median UMAP position of each group, for labels
group_centers <- function(cells, g) {
  aggregate(cbind(x, y) ~ g, data = data.frame(x = cells$x, y = cells$y, g = g), FUN = median)
}

# log1p(counts / host counts x scale factor) of one gene for every cell, from its per-gene file;
# cumsum(gap) gives the positions of the cells with counts > 0
read_expr <- function(ad, gene) {
  f <- file.path(ad$path, ad$gene_dir, ad$gene_files$file[match(gene, ad$gene_files$gene)])
  g <- qs2::qs_read(f, nthreads = 1)
  i <- cumsum(g$gap)
  v <- numeric(nrow(ad$cells))
  v[i] <- log1p(g$x * ad$scale_factor / ad$cells$host_counts[i])
  v
}

# cells x reference marker genes of normalized expression for the cells in keep, for
# snapseed_annotate()
hnoca_expr <- function(ad, keep) {
  genes <- ad$hnoca_genes
  new_i <- cumsum(keep)
  cols  <- lapply(genes, function(g) {
    f <- qs2::qs_read(file.path(ad$path, ad$gene_dir, ad$gene_files$file[match(g, ad$gene_files$gene)]),
                      nthreads = 1)
    i <- cumsum(f$gap)
    k <- keep[i]
    list(i = new_i[i[k]], x = (f$x * ad$scale_factor / ad$cells$host_counts[i])[k])
  })
  Matrix::sparseMatrix(i = unlist(lapply(cols, `[[`, "i")),
                       j = rep(seq_along(cols), vapply(cols, function(v) length(v$i), 1L)),
                       x = unlist(lapply(cols, `[[`, "x")),
                       dims = c(sum(keep), length(genes)), dimnames = list(NULL, genes))
}

# deepest HNOCA label per cluster with its path, score and runner-up; NA for clusters not in h
hnoca_deepest <- function(h, clusters) {
  h     <- h[match(clusters, h$cluster), ]
  lv    <- grep("^level\\d+$", names(h), value = TRUE)
  depth <- apply(h[, lv, drop = FALSE], 1, function(v) if (all(is.na(v))) NA else max(which(!is.na(v))))
  pick  <- function(prefix) {
    vapply(seq_len(nrow(h)), function(r) if (is.na(depth[r])) NA_character_ else as.character(h[[paste0(prefix, depth[r])]][r]), "")
  }
  data.frame(label = h$label, path = h$path, score = as.numeric(pick("score")), runner_up = pick("runner_up"))
}

# HNOCA type names as readable text: "upper_layer_neuron" -> "Upper layer neuron"
pretty_label <- function(x) {
  x <- gsub("_", " ", x)
  ifelse(is.na(x), "", paste0(toupper(substr(x, 1, 1)), substring(x, 2)))
}

# starter-panel cell types selected when a dataset loads: panel_default from the prep settings,
# or every type
panel_default_types <- function(ad) {
  types <- unique(ad$panel$cell_type)
  if (length(ad$panel_default) > 0) types[types %in% ad$panel_default] else types
}

cluster_labels_layer <- function(lab) {
  geom_label(data = lab, aes(x, y, label = g), inherit.aes = FALSE, size = 3, linewidth = 0,
             fill = scales::alpha("white", 0.7), label.padding = unit(0.1, "lines"))
}

# mark per cluster as a factor named by cluster
mark_factor <- function(m) {
  setNames(factor(ifelse(m$qc_mark == "", "None", m$qc_mark), levels = names(mark_cols)), m$cluster)
}

# % of each cluster's cells in each group of g, stacked; first bar (ref_name) = groups ref_g of the
# reference cells
share_plot <- function(cl, g, ref_g, pal, ref_name = "All cells") {
  v   <- 100 * prop.table(table(cl, g), 1)
  all <- 100 * prop.table(table(ref_g))
  d <- data.frame(cluster = factor(c(rep(ref_name, length(all)), rep(rownames(v), ncol(v))),
                                   levels = c(ref_name, levels(cl))),
                  group   = factor(c(names(all), rep(colnames(v), each = nrow(v))), levels = levels(g)),
                  v       = c(as.vector(all), as.vector(v)))
  ggplot(d, aes(cluster, v, fill = group)) +
    geom_col(width = 0.75) +
    scale_fill_manual(values = pal, drop = FALSE, name = NULL) +
    labs(y = "% of cells")
}

# QC value per cluster: bars (doublets, infected) or boxes (% mito, counts) filled by mark,
# % stressed bars per WNV status, or % of cells per condition stacked; dashed line = the same value
# over ref_cells (condition: first bar, named ref_name). Counts = host counts (WNV probes excluded).
qc_plot <- function(cells, cl, mark, metric, ref_cells, title, ref_name = "All cells") {
  fill_scale <- scale_fill_manual(values = mark_cols, drop = FALSE, name = NULL)
  if (metric == "condition") {
    p <- share_plot(cl, cells$condition, ref_cells$condition, cond_cols, ref_name)
    fill_scale <- NULL
  } else if (metric == "stressed") {
    validate(need(!is.null(cells$stressed), no_stress_msg))
    v <- 100 * tapply(cells$stressed, list(cl, cells$wnv_status), mean)
    d <- data.frame(cluster = factor(rep(rownames(v), ncol(v)), levels = levels(cl)),
                    status  = factor(rep(colnames(v), each = nrow(v)), levels = levels(cells$wnv_status)),
                    v       = as.vector(v))
    p <- ggplot(d, aes(cluster, v, fill = status)) +
      geom_col(position = position_dodge(width = 0.8), width = 0.75, na.rm = TRUE) +
      geom_hline(yintercept = 100 * mean(ref_cells$stressed), linetype = "dashed", colour = "#444444") +
      labs(y = "% stressed")
    fill_scale <- scale_fill_manual(values = wnv_cols, drop = FALSE, name = NULL)
  } else if (metric %in% c("mito", "counts")) {
    col <- if (metric == "mito") "mito" else "host_counts"
    d <- data.frame(cluster = cl, v = cells[[col]])
    d$mark <- mark[as.character(d$cluster)]
    p <- ggplot(d, aes(cluster, v, fill = mark)) +
      geom_boxplot(outlier.shape = NA, linewidth = 0.3, colour = "#333333") +
      geom_hline(yintercept = median(ref_cells[[col]]), linetype = "dashed", colour = "#444444")
    if (metric == "mito") {
      top <- max(tapply(d$v, d$cluster, function(v) grDevices::boxplot.stats(v)$stats[5]), na.rm = TRUE)
      p <- p + coord_cartesian(ylim = c(0, top)) + labs(y = "% mito")
    } else {
      whiskers <- unlist(tapply(log10(d$v), d$cluster, function(v) grDevices::boxplot.stats(v)$stats[c(1, 5)]))
      p <- p + scale_y_log10(labels = scales::label_comma()) +
        coord_cartesian(ylim = 10^range(whiskers, na.rm = TRUE)) +
        labs(y = "Counts per cell (log scale)")
    }
  } else {
    is_dbl  <- metric == "doublet"
    q       <- cluster_qc(cells, cl)
    ref_wnv <- ref_cells$strain != "Mock"
    ref     <- if (is_dbl) 100 * mean(ref_cells$doublet) else 100 * mean(ref_cells$wnv_status[ref_wnv] == "infected")
    d <- data.frame(cluster = factor(q$cluster, levels = q$cluster), mark = mark[q$cluster],
                    v = if (is_dbl) q$pct_doublet else q$pct_infected)
    p <- ggplot(d, aes(cluster, v, fill = mark)) +
      geom_col(width = 0.75) +
      geom_hline(yintercept = ref, linetype = "dashed", colour = "#444444") +
      labs(y = if (is_dbl) "% doublets" else "% infected")
  }
  p + fill_scale +
    labs(title = title, x = "Cluster") +
    theme_classic(base_size = 12) +
    theme(axis.text = element_text(colour = "black"), legend.position = "bottom")
}

# ---- UI ----
mark_buttons <- function(prefix, status_id) {
  div(class = "d-flex flex-wrap gap-2 align-items-center",
      actionButton(paste0(prefix, "_susp"), "Mark: Needs Removed"),
      actionButton(paste0(prefix, "_inv"), "Mark: Investigate Further"),
      actionButton(paste0(prefix, "_clear"), "Clear mark"),
      textOutput(status_id, inline = TRUE))
}

# marking tables scroll inside their own box with the header row pinned
table_css <- "
.table-scroll { max-height: 55vh; overflow: auto; }
.table-scroll thead th { position: sticky; top: 0; background: #fff; z-index: 2; }
"

# browser warning when the tab is closed with marks that were not exported
unsaved_js <- "
window.scannotateUnsaved = false;
window.addEventListener('beforeunload', function (e) {
  if (window.scannotateUnsaved) { e.preventDefault(); e.returnValue = ''; }
});
$(document).on('shiny:connected', function () {
  Shiny.addCustomMessageHandler('unsaved', function (x) { window.scannotateUnsaved = x; });
});
"

ui <- page_navbar(
  id       = "main",
  title    = "sc-annotate",
  theme    = bs_theme(version = 5),
  fillable = FALSE,
  header   = tags$head(tags$style(HTML(table_css)), tags$script(HTML(unsaved_js))),
  sidebar  = sidebar(
    width = 280,
    conditionalPanel("input.main == 'Data'", helpText("Load a dataset to begin.")),
    conditionalPanel("input.main != 'Data'",
                     selectInput("res", "Cluster resolution", choices = NULL)),
    conditionalPanel("['Genes', 'Cluster markers', 'Marker panel', 'Labels'].indexOf(input.main) >= 0",
                     selectInput("zoom_cluster", "Zoom to cluster", choices = c("All cells" = "")),
                     conditionalPanel("input.zoom_cluster != ''",
                                      selectInput("zoom_split", "Split by finer resolution",
                                                  choices = c("None" = "")))),
    conditionalPanel("input.main == 'Cluster QC'",
                     radioButtons("qc_metric", "Show",
                                  choices = c("Doublets" = "doublet", "% mito" = "mito", "% infected" = "infected",
                                              "Counts per cell" = "counts", "% stressed" = "stressed",
                                              "Share by condition" = "condition"))),
    conditionalPanel("input.main == 'Genes'",
                     selectizeInput("gene", "Gene", choices = NULL),
                     selectInput("color_by", "Color left UMAP by", choices = color_choices),
                     selectInput("below", "Plot below", choices = below_choices)),
    conditionalPanel("input.main == 'Marker panel'",
                     selectInput("panel_types", "Starter panel cell types", choices = NULL, multiple = TRUE),
                     textAreaInput("panel_genes", "Or paste genes (replaces the panel)", rows = 5,
                                   placeholder = "SOX2, PAX6, EOMES, ..."),
                     actionButton("panel_go", "Update dot plot", class = "btn-primary"),
                     uiOutput("panel_missing")),
    conditionalPanel("input.main == 'Genes' || input.main == 'Marker panel'",
                     tags$hr(),
                     checkboxInput("hide_marked", "Hide cells marked Needs Removed (any resolution)", FALSE),
                     uiOutput("hide_info"),
                     helpText("Expression is log-normalized counts."))
  ),
  nav_panel(
    "Data",
    card(
      card_header("Start"),
      tags$h6("1. Choose the data folder you were sent"),
      div(class = "d-flex flex-wrap gap-2 align-items-center mb-3",
          shinyFiles::shinyDirButton("pick_dir", "Choose data folder", "Choose the data folder you were sent",
                                     buttonType = "primary"),
          uiOutput("dir_status", inline = TRUE)),
      tags$h6("2. Name this dataset"),
      textInput("dataset_name", NULL, value = "", placeholder = "Used in the export file name"),
      tags$h6("3. Optional: continue from a results file you exported before"),
      fileInput("results_file", NULL, accept = ".csv", buttonLabel = "Choose results file",
                placeholder = "No file chosen"),
      uiOutput("results_file_status"),
      tags$h6("4. Start"),
      div(actionButton("load", "Start", class = "btn-primary")),
      uiOutput("data_summary")
    ),
    card(
      card_header("How this app works"),
      tags$ol(
        tags$li(tags$b("Cluster QC:"), " check doublets, % mito, % infected, counts and stressed cells per cluster. Mark clusters, or pieces",
                " of them, as Needs Removed or Investigate Further."),
        tags$li(tags$b("Genes, Cluster markers, Marker panel:"), " look at gene expression to work out what each",
                " cluster is."),
        tags$li(tags$b("Labels:"), " give each cluster a cell type. The HNOCA column is an automatic suggestion to",
                " start from."),
        tags$li(tags$b("Export:"), " save one file with your labels, marks and notes where you choose, and send it back.")
      ),
      tags$p("The resolution in the left sidebar sets the clusters on every page. Nothing is saved until you",
             "export; closing the app discards your work. To pick up where you left off, choose your exported",
             "file at step 3.")
    )
  ),
  nav_panel(
    "Cluster QC",
    layout_columns(col_widths = c(5, 7),
                   plotOutput("qc_umap", height = "480px"),
                   plotOutput("qc_clusters", height = "480px")),
    card(
      card_header("Clusters"),
      mark_buttons("mark", "mark_status"),
      helpText("Select rows, then click a mark button. Double-click a note to edit it."),
      div(class = "table-scroll", DT::DTOutput("qc_table"))
    ),
    card(
      card_header("Split a cluster at a finer resolution"),
      layout_columns(col_widths = c(3, 3, 6),
                     selectInput("split_cluster", "Cluster", choices = NULL),
                     selectInput("split_res", "Finer resolution", choices = NULL),
                     uiOutput("split_info")),
      layout_columns(col_widths = c(5, 7),
                     plotOutput("split_umap", height = "440px"),
                     plotOutput("split_clusters", height = "440px")),
      mark_buttons("split", "split_status"),
      helpText("Marking a piece marks only its cells inside the chosen cluster."),
      div(class = "table-scroll", DT::DTOutput("split_table"))
    )
  ),
  nav_panel(
    "Genes",
    layout_columns(col_widths = c(6, 6),
                   plotOutput("group_umap", height = "520px"),
                   plotOutput("gene_umap", height = "520px")),
    plotOutput("below_plot", height = "320px")
  ),
  nav_panel(
    "Cluster markers",
    card(
      card_header("Marker genes: each cluster vs all other cells"),
      layout_columns(col_widths = c(3, 3, 3, 3),
                     selectInput("mk_cluster", "Cluster", choices = NULL),
                     numericInput("mk_pct", "Min % of cluster expressing", 10, min = 0, max = 100, step = 5),
                     numericInput("mk_fc", "Min avg log2FC", 0.25, step = 0.25),
                     checkboxInput("mk_pos", "Positive markers only", TRUE)),
      uiOutput("mk_cluster_info"),
      mark_buttons("mk", "mk_status"),
      layout_columns(col_widths = c(9, 3),
                     textInput("mk_note", NULL, placeholder = "Annotation Note for this cluster", width = "100%"),
                     actionButton("mk_note_set", "Set note")),
      helpText("Click a gene to view it on the Genes page."),
      div(class = "table-scroll", DT::DTOutput("mk_table"))
    )
  ),
  nav_panel(
    "Marker panel",
    plotOutput("dotplot", height = "760px")
  ),
  nav_panel(
    "Labels",
    card(
      card_header("Cluster labels"),
      layout_columns(col_widths = c(4, 8),
                     selectizeInput("label_pick", "Cell type", choices = NULL,
                                    options = list(create = TRUE, placeholder = "Pick or type a cell type")),
                     div(class = "d-flex flex-wrap gap-2 align-items-end h-100 pb-3",
                         actionButton("label_apply", "Apply to selected rows", class = "btn-primary"),
                         actionButton("label_hnoca", "Use HNOCA label for selected"),
                         actionButton("label_clear", "Clear label for selected"))),
      checkboxInput("hnoca_exclude", "Show HNOCA labels without marked cells", FALSE),
      textOutput("label_status"),
      helpText("Every cluster needs a cell type before you export. Select rows and apply a cell type, or",
               "double-click a Cell type or Annotation note cell to type in it."),
      div(class = "table-scroll", DT::DTOutput("label_table"))
    )
  ),
  nav_panel(
    "Export",
    card(
      card_header("Export results"),
      helpText("The table below is what the file will contain. Choose where to save it, then send it back."),
      uiOutput("export_summary"),
      div(class = "d-flex flex-wrap gap-2 align-items-center",
          uiOutput("export_button"),
          textOutput("export_saved", inline = TRUE)),
      div(class = "table-scroll mt-3", DT::DTOutput("export_preview"))
    )
  ),
  nav_spacer(),
  nav_item(actionButton("go_export", "Export results", class = "btn-primary btn-sm"))
)

# ---- Server ----
server <- function(input, output, session) {
  ad    <- reactiveVal(NULL)
  store  <- reactiveValues()   # marks made in this session, by dataset folder and resolution column
  lstore <- reactiveValues()   # cell-type labels made in this session, same keys

  # ---- Data ----
  roots <- folder_roots()
  shinyFiles::shinyDirChoose(input, "pick_dir", roots = roots, session = session)

  first    <- find_datasets()[1]   # first dataset in the app's data folder, or NA
  data_dir <- reactiveVal(if (is.na(first)) NA_character_ else normalizePath(first, winslash = "/"))
  observeEvent(input$pick_dir, {
    p <- shinyFiles::parseDirPath(roots, input$pick_dir)
    if (length(p) == 1 && nzchar(p)) data_dir(normalizePath(as.character(p), winslash = "/"))
  })
  observeEvent(data_dir(), {
    if (!is.na(data_dir())) updateTextInput(session, "dataset_name", value = basename(data_dir()))
  })
  output$dir_status <- renderUI({
    p <- data_dir()
    if (is.na(p)) return(tags$span(class = "text-muted", "No folder chosen"))
    if (!file.exists(file.path(p, "app_data.qs2"))) {
      return(tags$span(class = "text-danger", p, "is not a data folder. Choose the folder you were sent."))
    }
    tags$span(class = "text-success", HTML("&#10003;"), p)
  })

  # dataset name for the export: the name typed on the Data page, or the name saved by prep
  ds_name <- reactive({
    n <- trimws(if (is.null(input$dataset_name)) "" else input$dataset_name)
    if (n == "") ad()$dataset else n
  })

  observeEvent(input$load, {
    p <- data_dir()
    if (is.na(p) || !file.exists(file.path(p, "app_data.qs2"))) {
      showNotification("This folder has no app_data.qs2. Choose the dataset folder.", type = "error")
      return()
    }
    d <- withProgress(message = "Loading data", qs2::qs_read(file.path(p, "app_data.qs2"), nthreads = 4))
    if (!identical(d$format_version, format_version)) {
      v <- if (is.null(d$format_version)) "none" else d$format_version
      showNotification(sprintf("%s does not match this version of the app (data format %s; the app reads %s).",
                               basename(p), v, format_version),
                       type = "error", duration = NULL)
      return()
    }
    d$path   <- p
    d$folder <- p
    set.seed(1234)
    d$draw_order <- sample(nrow(d$cells))
    mk_file <- file.path(p, if (is.null(d$markers_file)) "markers.qs2" else d$markers_file)
    d$markers <- if (file.exists(mk_file)) {
      withProgress(message = "Loading marker tables", qs2::qs_read(mk_file, nthreads = 4))
    }
    st_file <- file.path(p, "stress.qs2")
    if (file.exists(st_file)) {
      st <- qs2::qs_read(st_file, nthreads = 4)$stress
      if (identical(rownames(st), rownames(d$cells))) d$cells$stressed <- st$stressed
    }
    rl_file <- file.path(p, "reference_labels.qs2")
    if (file.exists(rl_file)) {
      rl <- qs2::qs_read(rl_file, nthreads = 4)
      if (identical(rownames(rl$labels), rownames(d$cells))) {
        d$cells$ref_label <- factor(rl$labels$label)
        d$cells$ref_score <- rl$labels$score
        d$ref_name        <- rl$reference
      }
    }
    ad(d)
    ref_choices <- if (!is.null(d$ref_name)) {
      setNames(c("ref_label", "ref_score"), sprintf("Reference %s (%s)", c("label", "score"), d$ref_name))
    }
    updateSelectInput(session, "color_by", choices = c(color_choices, ref_choices), selected = "cluster")
    updateSelectInput(session, "below", choices = c(below_choices[1], ref_choices, below_choices[-1]),
                      selected = "gene")
    n_clust <- vapply(d$res_cols, function(r) nlevels(d$cells[[r]]), integer(1))
    start   <- if (is.null(d$default_res)) d$res_vals[1] else d$default_res
    updateSelectInput(session, "res",
                      choices  = setNames(d$res_cols, sprintf("%s (%d clusters)", d$res_vals, n_clust)),
                      selected = d$res_cols[which.min(abs(d$res_vals - start))])
    updateSelectizeInput(session, "gene", choices = d$gene_files$gene, server = TRUE,
                         selected = if ("SOX2" %in% d$gene_files$gene) "SOX2" else d$genes[1])
    updateSelectInput(session, "panel_types", choices = unique(d$panel$cell_type),
                      selected = panel_default_types(d))
    nav_select("main", "Cluster QC")
  })

  output$data_summary <- renderUI({
    d <- ad()
    if (is.null(d)) return(NULL)
    tags$p(class = "mt-3",
           sprintf("Loaded %s: %s cells from %d samples; cluster resolutions %s.",
                   ds_name(), format(nrow(d$cells), big.mark = ","), length(unique(d$cells$sample)),
                   paste(d$res_vals, collapse = ", ")))
  })

  # ---- Clusters at the chosen resolution ----
  res_key_of <- function(col) as.character(ad()$res_vals[match(col, ad()$res_cols)])
  res_key <- reactive({
    d <- ad()
    req(d, input$res %in% d$res_cols)
    res_key_of(input$res)
  })
  clusters <- reactive({
    req(res_key())
    ad()$cells[[input$res]]
  })
  qc <- reactive(cluster_qc(ad()$cells, clusters()))

  # ---- Marks ----
  # marks at any resolution column: this session's copy, or no marks. parents = "" for a mark on
  # the whole cluster; for a piece marked in the split view, the clusters it was split from as
  # "<resolution column>=<cluster>", separated by ";"
  marks_at <- function(col) {
    m <- store[[paste(ad()$folder, col)]]
    if (is.null(m)) {
      m <- data.frame(cluster = levels(ad()$cells[[col]]), qc_mark = "", qc_note = "", parents = "")
    }
    m
  }

  # cells covered by mark k at resolution column col: the whole cluster, or for a piece only its
  # cells inside the clusters it was split from
  marked_cells <- function(col, m, k) {
    cells <- ad()$cells
    hit   <- cells[[col]] == m$cluster[k]
    if (m$parents[k] != "") {
      par <- strsplit(strsplit(m$parents[k], ";", fixed = TRUE)[[1]], "=", fixed = TRUE)
      hit <- hit & Reduce(`|`, lapply(par, function(p) cells[[p[1]]] == p[2]))
    }
    hit
  }

  parents_label <- function(p) {
    if (p == "") return("")
    par <- strsplit(strsplit(p, ";", fixed = TRUE)[[1]], "=", fixed = TRUE)
    paste(vapply(par, function(x) sprintf("res %s cluster %s", res_key_of(x[1]), x[2]), ""), collapse = "; ")
  }
  marks <- reactive({
    req(res_key())
    marks_at(input$res)
  })

  update_marks <- function(col, m) {
    store[[paste(ad()$folder, col)]] <- m
    session$sendCustomMessage("unsaved", TRUE)
  }

  # ---- Labels ----
  # cell type and note per cluster at any resolution column: this session's copy, or blank
  labels_at <- function(col) {
    l <- lstore[[paste(ad()$folder, col)]]
    if (is.null(l)) l <- data.frame(cluster = levels(ad()$cells[[col]]), cell_type = "", label_note = "")
    l
  }
  labels <- reactive({
    req(res_key())
    labels_at(input$res)
  })
  update_labels <- function(col, l) {
    lstore[[paste(ad()$folder, col)]] <- l
    session$sendCustomMessage("unsaved", TRUE)
  }

  # ---- Export ----
  # every cluster with a label, mark or note at any resolution; within = the clusters a marked
  # piece was split from ("" = whole cluster); cells = cells the mark covers (whole cluster if
  # not a piece)
  all_results <- reactive({
    d <- ad()
    req(d)
    rows <- lapply(d$res_cols, function(col) {
      m <- marks_at(col)
      l <- labels_at(col)
      k <- which(m$qc_mark != "" | m$qc_note != "" | l$cell_type != "" | l$label_note != "")
      if (length(k) == 0) return(NULL)
      key <- res_key_of(col)
      h   <- d$hnoca[[key]]
      data.frame(dataset     = ds_name(),
                 resolution  = key,
                 cluster     = m$cluster[k],
                 cell_type   = l$cell_type[k],
                 annotation_note = l$label_note[k],
                 hnoca_label = if (is.null(h)) "" else pretty_label(h$label[match(m$cluster[k], h$cluster)]),
                 qc_mark     = m$qc_mark[k],
                 within      = vapply(m$parents[k], parents_label, "", USE.NAMES = FALSE),
                 cells       = vapply(k, function(j) sum(marked_cells(col, m, j)), integer(1)),
                 qc_note     = m$qc_note[k])
    })
    out <- do.call(rbind, rows)
    if (is.null(out)) {
      out <- data.frame(dataset = character(0), resolution = character(0), cluster = character(0),
                        cell_type = character(0), annotation_note = character(0), hnoca_label = character(0),
                        qc_mark = character(0), within = character(0), cells = integer(0),
                        qc_note = character(0))
    }
    out
  })

  mark_status <- reactive({
    req(ad())
    sprintf("%d clusters labelled or marked (not saved until exported).", nrow(all_results()))
  })
  output$mark_status  <- renderText(mark_status())
  output$split_status <- renderText(mark_status())
  output$label_status <- renderText({
    l <- labels()
    sprintf("%d of %d clusters at resolution %s have a cell type.", sum(l$cell_type != ""), nrow(l), res_key())
  })

  observeEvent(input$go_export, nav_select("main", "Export"))

  # ---- Save the export file where the user chooses ----
  shinyFiles::shinyFileSave(input, "export_save", roots = roots, session = session)

  output$export_button <- renderUI({
    req(ad())
    shinyFiles::shinySaveButton("export_save", "Export results", "Save results as",
                                filename = sprintf("%s_results_%s", safe_name(ds_name()), format(Sys.Date(), "%Y-%m-%d")),
                                filetype = list(CSV = "csv"), buttonType = "primary", class = "btn-lg")
  })

  export_saved <- reactiveVal("")
  observeEvent(input$export_save, {
    req(ad())
    p <- shinyFiles::parseSavePath(roots, input$export_save)
    req(nrow(p) == 1)
    f <- normalizePath(as.character(p$datapath), winslash = "/", mustWork = FALSE)
    if (!grepl("\\.csv$", f, ignore.case = TRUE)) f <- paste0(f, ".csv")
    ok <- tryCatch({
      write.csv(all_results(), f, row.names = FALSE, na = "")
      TRUE
    }, error = function(e) {
      showNotification(paste("Could not save the file:", conditionMessage(e)), type = "error", duration = NULL)
      FALSE
    })
    if (ok) {
      session$sendCustomMessage("unsaved", FALSE)
      export_saved(sprintf("Saved %s at %s.", f, format(Sys.time(), "%H:%M")))
    }
  })
  output$export_saved <- renderText(export_saved())

  # ---- Continue from an exported results file ----
  # a file chosen before Start is loaded with the dataset; after Start, as soon as it is chosen
  results_pending <- reactiveVal(NULL)
  results_msg     <- reactiveVal(NULL)
  import_n        <- reactiveVal(0)   # number of files loaded; refreshes the label table and note box

  # cell types, notes and marks from a results file exported by this app. Nothing is loaded unless
  # every row's resolution, cluster and cell count match the loaded dataset. Clusters in the file
  # replace this session's values for those clusters; other clusters are kept.
  import_results <- function(f) {
    d   <- ad()
    bad <- function(msg) {
      results_msg(tags$span(class = "text-danger", f$name, "was not loaded:", msg))
      showNotification(paste(f$name, "was not loaded:", msg), type = "error", duration = NULL)
    }
    res_col <- function(x) d$res_cols[match(round(suppressWarnings(as.numeric(x)), 6), round(d$res_vals, 6))]
    has_cluster <- function(cols, cl) {
      mapply(function(c, k) !is.na(c) && k %in% levels(d$cells[[c]]), cols, cl, USE.NAMES = FALSE)
    }

    r <- tryCatch(utils::read.csv(f$datapath, colClasses = "character", na.strings = character(0),
                                  check.names = FALSE),
                  error = function(e) NULL)
    if (is.null(r) || !all(c("resolution", "cluster") %in% names(r))) {
      return(bad("it is not a results file exported by this app."))
    }
    if (nrow(r) == 0) return(bad("it has no clusters."))
    if (is.null(r$annotation_note)) r$annotation_note <- r$label_note
    for (k in c("cell_type", "annotation_note", "qc_mark", "within", "cells", "qc_note")) {
      if (is.null(r[[k]])) r[[k]] <- rep("", nrow(r))
    }
    r[] <- lapply(r, trimws)

    # "res 0.4 cluster 3; res 0.4 cluster 5" -> "<res col>=3;<res col>=5"; NA if not in this dataset
    parse_within <- function(w) {
      if (w == "") return("")
      m <- regmatches(w, gregexpr("res ([^;[:space:]]+) cluster ([^;[:space:]]+)", w))[[1]]
      p <- regmatches(m, regexec("res ([^;[:space:]]+) cluster ([^;[:space:]]+)", m))
      if (length(p) == 0) return(NA_character_)
      cols <- res_col(vapply(p, `[`, "", 2))
      cl   <- vapply(p, `[`, "", 3)
      if (!all(has_cluster(cols, cl))) return(NA_character_)
      paste(cols, cl, sep = "=", collapse = ";")
    }

    col     <- res_col(r$resolution)
    parents <- vapply(r$within, parse_within, "", USE.NAMES = FALSE)
    where   <- sprintf("resolution %s cluster %s", r$resolution, r$cluster)
    wrong   <- !has_cluster(col, r$cluster) | !r$qc_mark %in% c("", "Needs Removed", "Investigate Further") |
      is.na(parents)
    if (any(wrong)) {
      return(bad(paste("these rows do not match this dataset:", paste(where[wrong], collapse = ", "))))
    }
    dup <- duplicated(paste(col, r$cluster))
    if (any(dup)) return(bad(paste("these clusters are listed twice:", paste(where[dup], collapse = ", "))))

    new_m <- list()
    new_l <- list()
    for (cc in unique(col)) {
      k <- which(col == cc)
      m <- marks_at(cc)
      i <- match(r$cluster[k], m$cluster)
      m$qc_mark[i] <- r$qc_mark[k]
      m$qc_note[i] <- r$qc_note[k]
      m$parents[i] <- parents[k]
      l <- labels_at(cc)
      j <- match(r$cluster[k], l$cluster)
      l$cell_type[j]  <- r$cell_type[k]
      l$label_note[j] <- r$annotation_note[k]
      new_m[[cc]] <- m
      new_l[[cc]] <- l
    }

    n_cells <- vapply(seq_len(nrow(r)), function(i) {
      m <- new_m[[col[i]]]
      sum(marked_cells(col[i], m, match(r$cluster[i], m$cluster)))
    }, integer(1))
    n_file <- suppressWarnings(as.integer(r$cells))
    wrong  <- !is.na(n_file) & n_file != n_cells
    if (any(wrong)) {
      return(bad(paste("the cell counts differ from this dataset for", paste(where[wrong], collapse = ", "),
                       "- was it exported from another dataset?")))
    }

    for (cc in names(new_m)) {
      store[[paste(d$folder, cc)]]  <- new_m[[cc]]
      lstore[[paste(d$folder, cc)]] <- new_l[[cc]]
    }
    import_n(import_n() + 1)
    # sidebar resolution: the coarsest one with a cell type in the file (or any row)
    shown <- unique(col[r$cell_type != ""])
    if (length(shown) == 0) shown <- unique(col)
    shown <- shown[which.min(d$res_vals[match(shown, d$res_cols)])]
    updateSelectInput(session, "res", selected = shown)
    msg <- sprintf("Loaded %s%s: %d cell types, %d marks and %d notes at resolution %s. Showing resolution %s.",
                   f$name, if (isTRUE(f$in_folder)) " from the data folder" else "",
                   sum(r$cell_type != ""), sum(r$qc_mark != ""),
                   sum(r$annotation_note != "") + sum(r$qc_note != ""),
                   paste(unique(r$resolution), collapse = ", "), res_key_of(shown))
    results_msg(tags$span(class = "text-success", HTML("&#10003;"), msg))
    showNotification(msg, type = "message", duration = 15)
  }

  observeEvent(input$results_file, {
    f <- input$results_file
    if (is.null(ad())) {
      results_pending(f)
      results_msg(tags$span(class = "text-muted", f$name, "will be loaded when you click Start."))
    } else {
      import_results(f)
    }
  })
  # step 3 names the annotations file in the chosen data folder before Start
  observeEvent(data_dir(), {
    p <- data_dir()
    if (is.na(p) || !is.null(ad()) || !is.null(results_pending())) return()
    f <- folder_results(p)
    results_msg(if (!is.null(f)) {
      tags$span(class = "text-success", HTML("&#10003;"),
                sprintf("%s found in the data folder; it will be loaded when you click Start.", f$name))
    })
  })

  # no file chosen: the annotations file in the data folder, unless this session already holds labels
  # or marks for the folder
  observeEvent(ad(), {
    f <- results_pending()
    if (is.null(f) && !any(startsWith(c(names(store), names(lstore)), paste0(ad()$folder, " ")))) {
      f <- folder_results(ad()$folder)
    }
    req(f)
    results_pending(NULL)
    import_results(f)
  })
  output$results_file_status <- renderUI(results_msg())

  # ---- Export page ----
  output$export_summary <- renderUI({
    validate(need(ad(), "Load a dataset on the Data tab first."))
    r       <- all_results()
    l       <- labels()
    missing <- l$cluster[l$cell_type == ""]
    lab_res <- unique(r$resolution[r$cell_type != ""])
    tagList(
      if (length(missing) > 0) {
        tags$p(class = "text-danger fw-bold",
               sprintf("Clusters at resolution %s without a cell type: %s. Assign them on the Labels page before exporting.",
                       res_key(), paste(missing, collapse = ", ")))
      },
      tags$p(sprintf("%d clusters labelled%s; %d marks covering %s cells; %d rows in the file.",
                     sum(r$cell_type != ""),
                     if (length(lab_res) > 0) sprintf(" (resolution %s)", paste(lab_res, collapse = ", ")) else "",
                     sum(r$qc_mark != ""), format(sum(cell_marks() != "None"), big.mark = ","), nrow(r)))
    )
  })

  output$export_preview <- DT::renderDT({
    validate(need(ad(), ""))
    DT::datatable(all_results(), rownames = FALSE, selection = "none", options = list(dom = "t", pageLength = -1))
  })

  set_mark <- function(value) {
    sel <- input$qc_table_rows_selected
    if (length(sel) == 0) {
      showNotification("Select one or more clusters in the table first.", type = "warning")
      return()
    }
    m <- marks()
    m$qc_mark[sel] <- value
    m$parents[sel] <- ""
    update_marks(input$res, m)
  }
  observeEvent(input$mark_susp,  set_mark("Needs Removed"))
  observeEvent(input$mark_inv,   set_mark("Investigate Further"))
  observeEvent(input$mark_clear, set_mark(""))

  observeEvent(input$qc_table_cell_edit, {
    m <- marks()
    m$qc_note[input$qc_table_cell_edit$row] <- as.character(input$qc_table_cell_edit$value)
    update_marks(input$res, m)
  })

  # marks at finer resolutions whose covered cells make up at least min_piece of a cluster
  # per cluster at resolution column at_col: marked finer clusters holding >= min_piece of its cells
  marked_pieces_at <- function(at_col) {
    d    <- ad()
    cl   <- d$cells[[at_col]]
    n_cl <- tabulate(cl, nbins = nlevels(cl))
    out  <- rep("", nlevels(cl))
    for (col in d$res_cols[d$res_vals > as.numeric(res_key_of(at_col))]) {
      m <- marks_at(col)
      for (k in which(m$qc_mark != "")) {
        n_hit <- tabulate(cl[marked_cells(col, m, k)], nbins = nlevels(cl))
        p     <- which(n_hit / n_cl >= min_piece)
        txt   <- sprintf("res %s: %s (%s)", res_key_of(col), m$cluster[k], m$qc_mark[k])
        out[p] <- ifelse(out[p] == "", txt, paste(out[p], txt, sep = "; "))
      }
    }
    out
  }
  marked_pieces <- reactive({
    req(res_key())
    marked_pieces_at(input$res)
  })

  # ---- Cluster table ----
  output$qc_table <- DT::renderDT({
    validate(need(ad(), "Load a dataset on the Data tab first."))
    q <- qc()
    m <- marks()
    tab <- data.frame(Cluster = q$cluster, Mark = m$qc_mark, Note = m$qc_note, Cells = q$cells,
                      `% doublet` = round(q$pct_doublet, 1),
                      `Median % mito` = round(q$median_mito, 2),
                      `% infected (WNV samples)` = round(q$pct_infected, 1),
                      `Marked pieces` = marked_pieces(),
                      check.names = FALSE)
    DT::datatable(tab, rownames = FALSE, selection = "multiple",
                  editable = list(target = "cell", disable = list(columns = c(0, 1, 3, 4, 5, 6, 7))),
                  options = list(dom = "t", pageLength = -1)) |>
      DT::formatStyle("Mark", target = "row",
                      backgroundColor = DT::styleEqual(c("Needs Removed", "Investigate Further"),
                                                       c("#fde3d3", "#e8dcf7")))
  })

  # ---- UMAP coloured by the chosen QC value ----
  output$qc_umap <- renderPlot({
    validate(need(ad(), "Load a dataset on the Data tab first."))
    cells <- ad()$cells
    p <- switch(input$qc_metric,
      doublet = {
        d <- data.frame(x = cells$x, y = cells$y,
                        g = factor(ifelse(cells$doublet, "Doublet", "Singlet"), levels = c("Singlet", "Doublet")))
        ggplot(d[order(d$g), ], aes(x, y)) +
          umap_points(aes(colour = g), pointsize = 1.4, pixels = c(800, 800)) +
          scale_colour_manual(values = c(Singlet = "#e3e3e3", Doublet = "#257de0"), name = NULL) +
          guides(colour = guide_legend(override.aes = list(size = 3))) +
          labs(title = sprintf("DoubletFinder flags (%.1f%% of cells)", 100 * mean(cells$doublet)))
      },
      mito = {
        d <- data.frame(x = cells$x, y = cells$y, v = cells$mito)
        ggplot(d[order(d$v), ], aes(x, y)) +
          umap_points(aes(colour = v), pointsize = 1.4, pixels = c(800, 800)) +
          scale_colour_gradientn(colours = expr_cols,
                                 limits = c(0, stats::quantile(cells$mito, 0.99, names = FALSE)),
                                 oob = scales::squish, name = "% mito") +
          labs(title = sprintf("%% mito (median of all cells %.2f%%)", median(cells$mito)))
      },
      infected = {
        wnv <- cells$strain != "Mock"
        d <- data.frame(x = cells$x, y = cells$y, g = cells$wnv_status)
        ggplot(d[order(d$g), ], aes(x, y)) +
          umap_points(aes(colour = g), pointsize = 1.4, pixels = c(800, 800)) +
          scale_colour_manual(values = wnv_cols, name = NULL) +
          guides(colour = guide_legend(override.aes = list(size = 3))) +
          labs(title = sprintf("WNV status (%.1f%% of WNV-sample cells infected)",
                               100 * mean(cells$wnv_status[wnv] == "infected")))
      },
      counts = {
        d <- data.frame(x = cells$x, y = cells$y, v = cells$host_counts)
        ggplot(d[order(d$v), ], aes(x, y)) +
          umap_points(aes(colour = v), pointsize = 1.4, pixels = c(800, 800)) +
          scale_colour_gradientn(colours = expr_cols, transform = "log10",
                                 limits = stats::quantile(cells$host_counts, c(0.01, 0.99), names = FALSE),
                                 oob = scales::squish, name = "Counts",
                                 labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
          labs(title = sprintf("Counts per cell, WNV probes excluded (median of all cells %s)",
                               format(median(cells$host_counts), big.mark = ",")))
      },
      stressed = {
        validate(need(!is.null(cells$stressed), no_stress_msg))
        d <- data.frame(x = cells$x, y = cells$y,
                        g = factor(ifelse(cells$stressed, "Stressed", "Not stressed"),
                                   levels = c("Not stressed", "Stressed")))
        ggplot(d[order(d$g), ], aes(x, y)) +
          umap_points(aes(colour = g), pointsize = 1.4, pixels = c(800, 800)) +
          scale_colour_manual(values = c("Not stressed" = "#e3e3e3", Stressed = "#257de0"), name = NULL) +
          guides(colour = guide_legend(override.aes = list(size = 3))) +
          labs(title = sprintf("Gruffi stressed cells (%.1f%% of cells)", 100 * mean(cells$stressed)))
      },
      condition = {
        d <- data.frame(x = cells$x, y = cells$y, g = cells$condition)[ad()$draw_order, ]
        ggplot(d, aes(x, y)) +
          umap_points(aes(colour = g), pointsize = 1.4, pixels = c(800, 800)) +
          scale_colour_manual(values = cond_cols, name = NULL) +
          guides(colour = guide_legend(override.aes = list(size = 3))) +
          labs(title = "Condition")
      })
    p + cluster_labels_layer(group_centers(cells, clusters())) +
      theme_umap(base_size = 12)
  })

  # ---- Per-cluster plot ----
  output$qc_clusters <- renderPlot({
    validate(need(ad(), "Load a dataset on the Data tab first."))
    cells     <- ad()$cells
    ref_label <- c(doublet   = "dashed line = % doublets in all cells",
                   mito      = "dashed line = median % mito of all cells",
                   infected  = "dashed line = % infected in all WNV-sample cells",
                   counts    = "dashed line = median counts of all cells",
                   stressed  = "dashed line = % stressed in all cells",
                   condition = "first bar = all cells")
    qc_plot(cells, clusters(), mark_factor(marks()), input$qc_metric, cells,
            sprintf("%s per cluster (resolution %s); %s",
                    metric_title[input$qc_metric], res_key(), ref_label[input$qc_metric]))
  })

  # ---- Split view: choices ----
  observeEvent(list(ad(), input$res), {
    req(res_key())
    d     <- ad()
    finer <- d$res_cols[d$res_vals > as.numeric(res_key())]
    updateSelectInput(session, "split_cluster", choices = levels(clusters()))
    updateSelectInput(session, "split_res", choices = setNames(finer, d$res_vals[d$res_cols %in% finer]),
                      selected = utils::tail(finer, 1))
  })

  observeEvent(input$qc_table_rows_selected, {
    sel <- input$qc_table_rows_selected
    if (length(sel) == 1) {
      updateSelectInput(session, "split_cluster", selected = qc()$cluster[sel])
      updateSelectInput(session, "mk_cluster", selected = qc()$cluster[sel])
    }
  })

  # ---- Split view: the chosen cluster's cells by finer cluster ----
  split_data <- reactive({
    d  <- ad()
    cl <- clusters()
    req(input$split_cluster %in% levels(cl), input$split_res %in% d$res_cols)
    fine      <- d$cells[[input$split_res]]
    s         <- split_pieces(fine, cl == input$split_cluster)
    s$n_total <- as.vector(table(fine))[match(s$pieces, levels(fine))]
    s$key     <- res_key_of(input$split_res)
    s
  })

  output$split_info <- renderUI({
    d <- ad()
    req(d, res_key())
    if (!any(d$res_vals > as.numeric(res_key()))) {
      return(helpText(sprintf("No resolution finer than %s in this dataset.", res_key())))
    }
    s <- split_data()
    helpText(sprintf("Cluster %s: %s cells in %d pieces at resolution %s%s.",
                     input$split_cluster, format(sum(s$in_par), big.mark = ","), length(s$pieces), s$key,
                     if (s$n_hidden > 0) sprintf("; %d cells in smaller pieces not shown", s$n_hidden) else ""))
  })

  output$split_umap <- renderPlot({
    s     <- split_data()
    cells <- ad()$cells
    par   <- cells[s$in_par, ]
    piece <- as.character(s$fine_all)
    piece[!piece %in% s$pieces] <- "smaller pieces"
    lev   <- c(s$pieces, if (any(piece == "smaller pieces")) "smaller pieces")
    pal   <- c(setNames(scales::hue_pal()(length(s$pieces)), s$pieces), "smaller pieces" = "#9c9c9c")

    win <- zoom_window(par$x, par$y)
    xr  <- win$x
    yr  <- win$y
    bg  <- cells[!s$in_par & cells$x > xr[1] & cells$x < xr[2] & cells$y > yr[1] & cells$y < yr[2], c("x", "y")]

    in_piece <- piece %in% s$pieces
    lab <- group_centers(par[in_piece, ], factor(piece[in_piece], levels = s$pieces))
    ggplot(data.frame(x = par$x, y = par$y, g = factor(piece, levels = lev)), aes(x, y)) +
      umap_points(data = bg, colour = "#ececec", pointsize = 2.5, pixels = c(800, 800)) +
      umap_points(aes(colour = g), pointsize = 2.5, pixels = c(800, 800)) +
      scale_colour_manual(values = pal, name = NULL) +
      guides(colour = guide_legend(override.aes = list(size = 3))) +
      cluster_labels_layer(lab) +
      coord_cartesian(xlim = xr, ylim = yr) +
      labs(title = sprintf("Cluster %s (resolution %s) by cluster at resolution %s",
                           input$split_cluster, res_key(), s$key)) +
      theme_umap(base_size = 12)
  })

  output$split_clusters <- renderPlot({
    s     <- split_data()
    par   <- ad()$cells[s$in_par, ]
    keep  <- s$fine_all %in% s$pieces
    ref_label <- c(doublet   = "dashed line = %% doublets in all of cluster %s",
                   mito      = "dashed line = median %% mito of cluster %s",
                   infected  = "dashed line = %% infected in cluster %s (WNV samples)",
                   counts    = "dashed line = median counts of cluster %s",
                   stressed  = "dashed line = %% stressed in all of cluster %s",
                   condition = "first bar = all of cluster %s")
    qc_plot(par[keep, ], factor(s$fine_all[keep], levels = s$pieces), mark_factor(marks_at(input$split_res)),
            input$qc_metric, par,
            sprintf(paste("%s per piece at resolution %s;", ref_label[input$qc_metric]),
                    metric_title[input$qc_metric], s$key, input$split_cluster),
            ref_name = sprintf("All of %s", input$split_cluster))
  })

  # ---- Split view: table and marks ----
  output$split_table <- DT::renderDT({
    s    <- split_data()
    par  <- ad()$cells[s$in_par, ]
    keep <- s$fine_all %in% s$pieces
    q    <- cluster_qc(par[keep, ], factor(s$fine_all[keep], levels = s$pieces))
    m    <- marks_at(input$split_res)
    i    <- match(s$pieces, m$cluster)
    tab <- data.frame(Piece = s$pieces, Mark = m$qc_mark[i], Note = m$qc_note[i],
                      `Cells from cluster` = s$n_in,
                      `% of piece in cluster` = round(100 * s$n_in / s$n_total, 1),
                      `% doublet` = round(q$pct_doublet, 1),
                      `Median % mito` = round(q$median_mito, 2),
                      `% infected (WNV samples)` = round(q$pct_infected, 1),
                      check.names = FALSE)
    DT::datatable(tab, rownames = FALSE, selection = "multiple",
                  editable = list(target = "cell", disable = list(columns = c(0, 1, 3, 4, 5, 6, 7))),
                  options = list(dom = "t", pageLength = -1)) |>
      DT::formatStyle("Mark", target = "row",
                      backgroundColor = DT::styleEqual(c("Needs Removed", "Investigate Further"),
                                                       c("#fde3d3", "#e8dcf7")))
  })

  set_split_mark <- function(value) {
    sel <- input$split_table_rows_selected
    if (length(sel) == 0) {
      showNotification("Select one or more pieces in the split table first.", type = "warning")
      return()
    }
    s <- split_data()
    m <- marks_at(input$split_res)
    i <- match(s$pieces[sel], m$cluster)
    m$qc_mark[i] <- value
    if (value == "") {
      m$parents[i] <- ""
    } else {
      par <- paste0(input$res, "=", input$split_cluster)
      m$parents[i] <- vapply(m$parents[i], function(p) {
        paste(unique(c(if (p != "") strsplit(p, ";", fixed = TRUE)[[1]], par)), collapse = ";")
      }, "", USE.NAMES = FALSE)
      tag <- sprintf("part of res %s cluster %s", res_key(), input$split_cluster)
      ii  <- i[!grepl(tag, m$qc_note[i], fixed = TRUE)]
      m$qc_note[ii] <- ifelse(m$qc_note[ii] == "", tag, paste(m$qc_note[ii], tag, sep = "; "))
    }
    update_marks(input$split_res, m)
  }
  observeEvent(input$split_susp,  set_split_mark("Needs Removed"))
  observeEvent(input$split_inv,   set_split_mark("Investigate Further"))
  observeEvent(input$split_clear, set_split_mark(""))

  observeEvent(input$split_table_cell_edit, {
    s <- split_data()
    m <- marks_at(input$split_res)
    i <- match(s$pieces[input$split_table_cell_edit$row], m$cluster)
    m$qc_note[i] <- as.character(input$split_table_cell_edit$value)
    update_marks(input$split_res, m)
  })

  # ---- Marked cells ----
  # mark per cell from marks at any resolution; Needs Removed wins over Investigate Further
  cell_marks <- reactive({
    d   <- ad()
    req(d)
    out <- rep("None", nrow(d$cells))
    for (lv in c("Investigate Further", "Needs Removed")) {
      for (col in d$res_cols) {
        m <- marks_at(col)
        for (k in which(m$qc_mark == lv)) out[marked_cells(col, m, k)] <- lv
      }
    }
    factor(out, levels = names(mark_umap_cols))
  })

  # hide toggle drops only cells marked Needs Removed; Investigate Further cells stay shown
  keep_cells <- reactive({
    if (isTRUE(input$hide_marked)) cell_marks() != "Needs Removed" else rep(TRUE, nrow(ad()$cells))
  })

  output$hide_info <- renderUI({
    req(ad())
    n <- sum(cell_marks() == "Needs Removed")
    if (n == 0) return(helpText("No cells are marked Needs Removed yet."))
    helpText(sprintf("%s cells are marked Needs Removed%s.", format(n, big.mark = ","),
                     if (isTRUE(input$hide_marked)) " and are hidden" else ""))
  })

  gene_vals <- reactive({
    d <- ad()
    req(d, input$gene %in% d$gene_files$gene)
    read_expr(d, input$gene)
  })

  # ---- Zoom to one cluster, optionally split at a finer resolution (Genes, Cluster markers,
  # Marker panel, Labels) ----
  observeEvent(list(ad(), input$res), {
    req(res_key())
    d     <- ad()
    finer <- d$res_cols[d$res_vals > as.numeric(res_key())]
    updateSelectInput(session, "zoom_cluster", choices = c("All cells" = "", levels(clusters())), selected = "")
    updateSelectInput(session, "zoom_split", selected = "",
                      choices = c("None" = "", setNames(finer, d$res_vals[d$res_cols %in% finer])))
  })

  # NULL = all cells; else the cluster, its cells, UMAP window and (if split) its pieces
  zoom <- reactive({
    z <- input$zoom_cluster
    if (is.null(z) || !z %in% levels(clusters())) return(NULL)
    d      <- ad()
    in_par <- clusters() == z
    split  <- if (isTRUE(input$zoom_split %in% d$res_cols)) {
      c(split_pieces(d$cells[[input$zoom_split]], in_par), key = res_key_of(input$zoom_split))
    }
    list(cluster = z, in_par = in_par, win = zoom_window(d$cells$x[in_par], d$cells$y[in_par]),
         split = split)
  })

  # clusters listed on Cluster markers and Labels: every cluster at the sidebar resolution, the
  # zoomed cluster, or its pieces as clusters of the finer resolution (whole clusters there)
  view <- reactive({
    z <- zoom()
    if (is.null(z$split)) {
      list(col = input$res, key = res_key(), rows = if (is.null(z)) levels(clusters()) else z$cluster)
    } else {
      list(col = input$zoom_split, key = z$split$key, rows = z$split$pieces)
    }
  })

  # piece per cell of the zoomed cluster ("smaller pieces" below min_piece; NA outside the cluster)
  zoom_piece <- function(z, n) {
    s     <- z$split
    piece <- rep(NA_character_, n)
    piece[z$in_par] <- ifelse(as.character(s$fine_all) %in% s$pieces, as.character(s$fine_all), "smaller pieces")
    factor(piece, levels = c(s$pieces, "smaller pieces"))
  }

  # pale cells around the zoomed cluster (lighter than the zero-expression grey)
  zoom_background <- function(z, cells, keep) {
    bg <- cells[keep & !z$in_par & cells$x > z$win$x[1] & cells$x < z$win$x[2] &
                  cells$y > z$win$y[1] & cells$y < z$win$y[2], c("x", "y")]
    umap_points(data = bg, colour = "#f5f5f5", pointsize = 2.5, pixels = c(900, 900))
  }

  zoom_title <- function(z) {
    sprintf("Cluster %s (resolution %s)%s", z$cluster, res_key(),
            if (is.null(z$split)) "" else sprintf(" by cluster at resolution %s", z$split$key))
  }

  # ---- Genes: UMAP coloured by groups ----
  output$group_umap <- renderPlot({
    validate(need(ad(), "Load a dataset on the Data tab first."))
    cells <- ad()$cells
    keep  <- keep_cells()
    z     <- zoom()
    show  <- if (is.null(z)) keep else keep & z$in_par
    # split zoom: labels = pieces; colour = pieces when colouring by cluster
    piece <- if (!is.null(z$split)) zoom_piece(z, nrow(cells))
    by_piece <- !is.null(piece) && input$color_by == "cluster"
    lab <- if (is.null(piece)) {
      group_centers(cells[show, ], droplevels(clusters()[show]))
    } else {
      in_p <- show & piece %in% z$split$pieces
      group_centers(cells[in_p, ], droplevels(piece[in_p]))
    }
    g <- if (by_piece) piece else switch(input$color_by,
                cluster    = clusters(),
                labels     = {
                  l <- labels()
                  v <- l$cell_type[match(clusters(), l$cluster)]
                  v[is.na(v) | v == ""] <- "(no label)"
                  factor(v)
                },
                hnoca      = {
                  # split zoom: labels of the clusters at the finer resolution; cells in smaller
                  # pieces grey
                  key <- if (is.null(z$split)) res_key() else z$split$key
                  cl  <- if (is.null(z$split)) clusters() else cells[[input$zoom_split]]
                  h   <- ad()$hnoca[[key]]
                  validate(need(h, "This dataset has no HNOCA draft labels."))
                  v   <- h$label[match(cl, h$cluster)]
                  lev <- sort(unique(h$label))
                  if (!is.null(piece)) {
                    v[which(piece == "smaller pieces")] <- "smaller pieces"
                    lev <- c(lev, "smaller pieces")
                  }
                  factor(v, levels = lev)
                },
                donor      = cells$donor,
                condition  = cells$condition,
                wnv_status = cells$wnv_status,
                doublet    = factor(ifelse(cells$doublet, "Doublet", "Singlet"), levels = c("Singlet", "Doublet")),
                marks      = cell_marks(),
                ref_label  = {
                  validate(need(!is.null(cells$ref_label), no_ref_msg))
                  cells$ref_label
                },
                ref_score  = {
                  validate(need(!is.null(cells$ref_score), no_ref_msg))
                  cells$ref_score
                })
    # reference score: continuous colours; every other choice: one colour per group
    cont <- !by_piece && input$color_by == "ref_score"
    pal <- if (cont) NULL else if (by_piece) {
      c(setNames(scales::hue_pal()(length(z$split$pieces)), z$split$pieces), "smaller pieces" = "#9c9c9c")
    } else {
      switch(input$color_by,
             donor      = setNames(donor_cols[seq_len(nlevels(g))], levels(g)),
             condition  = cond_cols,
             wnv_status = wnv_cols,
             doublet    = c(Singlet = "#e3e3e3", Doublet = "#257de0"),
             marks      = mark_umap_cols,
             setNames(scales::hue_pal()(nlevels(g)), levels(g)))
    }
    if ("(no label)" %in% names(pal)) pal["(no label)"] <- "#e3e3e3"
    if ("smaller pieces" %in% names(pal)) pal["smaller pieces"] <- "#9c9c9c"
    ord  <- if (input$color_by %in% c("doublet", "marks", "wnv_status")) order(g) else ad()$draw_order
    ord  <- ord[show[ord]]
    d    <- data.frame(x = cells$x, y = cells$y, g = g)[ord, ]

    p <- ggplot(d, aes(x, y)) +
      (if (!is.null(z)) zoom_background(z, cells, keep)) +
      umap_points(aes(colour = g), pointsize = if (is.null(z)) 1.4 else 2.5, pixels = c(900, 900)) +
      (if (cont) scale_colour_gradientn(colours = expr_cols, limits = c(0, 1), name = "Max score")
       else scale_colour_manual(values = pal, name = NULL, drop = by_piece || !is.null(z) || input$color_by == "ref_label")) +
      cluster_labels_layer(lab) +
      (if (is.null(z)) coord_cartesian(xlim = range(cells$x), ylim = range(cells$y))
       else coord_cartesian(xlim = z$win$x, ylim = z$win$y)) +
      labs(title = if (is.null(z)) sprintf("Resolution %s; labels = cluster numbers", res_key()) else zoom_title(z)) +
      theme_umap(base_size = 12) +
      theme(legend.position = "right")
    if (input$color_by == "cluster" && !by_piece) {
      p + guides(colour = "none")
    } else if (cont) {
      p
    } else {
      p + guides(colour = guide_legend(override.aes = list(size = 3)))
    }
  })

  # ---- Genes: expression on the UMAP and by cluster ----
  output$gene_umap <- renderPlot({
    validate(need(ad(), "Load a dataset on the Data tab first."))
    cells <- ad()$cells
    keep  <- keep_cells()
    z     <- zoom()
    v     <- gene_vals()
    top   <- if (any(v[keep] > 0)) stats::quantile(v[keep][v[keep] > 0], 0.99, names = FALSE) else 1
    show  <- if (is.null(z)) keep else keep & z$in_par
    d     <- data.frame(x = cells$x, y = cells$y, v = v)[show, ]
    d     <- d[order(d$v), ]
    lab   <- NULL
    if (!is.null(z$split)) {
      g    <- zoom_piece(z, nrow(cells))
      in_p <- show & g %in% z$split$pieces
      lab  <- cluster_labels_layer(group_centers(cells[in_p, ], droplevels(g[in_p])))
    }
    ggplot(d, aes(x, y)) +
      (if (!is.null(z)) zoom_background(z, cells, keep)) +
      umap_points(aes(colour = v), pointsize = if (is.null(z)) 1.4 else 2.5, pixels = c(900, 900)) +
      scale_colour_gradientn(colours = expr_cols, limits = c(0, top), oob = scales::squish,
                             name = "log1p\nexpr") +
      lab +
      (if (is.null(z)) coord_cartesian(xlim = range(cells$x), ylim = range(cells$y))
       else coord_cartesian(xlim = z$win$x, ylim = z$win$y)) +
      labs(title = sprintf("%s%s: expressed in %.1f%% of %s cells shown", input$gene,
                           if (is.null(z)) "" else paste(" in cluster", z$cluster),
                           100 * mean(d$v > 0), format(nrow(d), big.mark = ","))) +
      theme_umap(base_size = 12) +
      theme(legend.position = "right")
  })

  # ---- Genes: per-cluster plot below the UMAPs ----
  # clusters at the sidebar resolution, or the pieces of a split zoom; QC choices drawn as on
  # Cluster QC; reference (dashed line or first bar) = all cells shown, or all of the zoomed cluster
  output$below_plot <- renderPlot({
    validate(need(ad(), "Load a dataset on the Data tab first."))
    d     <- ad()
    cells <- d$cells
    keep  <- keep_cells()
    z     <- zoom()
    m     <- input$below
    req(m)
    if (!is.null(z$split)) {
      g      <- zoom_piece(z, length(keep))
      sel    <- keep & g %in% z$split$pieces
      cl     <- droplevels(factor(g[sel], levels = z$split$pieces))
      ref    <- keep & z$in_par
      ref_of <- sprintf("all of cluster %s", z$cluster)
      what   <- sprintf("in cluster %s (resolution %s) by cluster at resolution %s", z$cluster, res_key(),
                        z$split$key)
      mark   <- mark_factor(marks_at(input$zoom_split))
    } else {
      sel    <- keep
      cl     <- droplevels(clusters()[sel])
      ref    <- keep
      ref_of <- "all cells"
      what   <- sprintf("by cluster at resolution %s", res_key())
      mark   <- mark_factor(marks())
    }
    validate(need(any(sel), "No cells shown."))
    ref_name <- paste0(toupper(substr(ref_of, 1, 1)), substring(ref_of, 2))

    if (m %in% c("doublet", "stressed", "mito", "counts")) {
      ref_text <- c(doublet  = "dashed line = %% doublets in %s",
                    stressed = "dashed line = %% stressed in %s",
                    mito     = "dashed line = median %% mito of %s",
                    counts   = "dashed line = median counts of %s")
      return(qc_plot(cells[sel, ], cl, mark, m, cells[ref, ],
                     sprintf("%s %s; %s", metric_title[m], what, sprintf(ref_text[m], ref_of))))
    }

    if (m %in% c("gene", "ref_score")) {
      if (m == "gene") {
        v     <- gene_vals()[sel]
        pct   <- tapply(v > 0, cl, mean)
        lab   <- data.frame(cluster = names(pct), y = max(v) * 1.05, txt = sprintf("%.0f%%", 100 * pct))
        extra <- geom_text(data = lab, aes(cluster, y, label = txt), size = 3, colour = "#666666")
        title <- sprintf("%s %s (dot = mean; text = %% of cells expressing)", input$gene, what)
        y_lab <- "log1p expr"
      } else {
        validate(need(!is.null(cells$ref_score), no_ref_msg))
        v     <- cells$ref_score[sel]
        extra <- NULL
        title <- sprintf("%s label score %s (dot = mean)", d$ref_name, what)
        y_lab <- "Score"
      }
      p <- ggplot(data.frame(cluster = cl, v = v), aes(cluster, v)) +
        geom_violin(scale = "width", fill = "#84b9f3", colour = NA) +
        stat_summary(fun = mean, geom = "point", size = 1.5, colour = "#0e3d7e") +
        extra +
        labs(y = y_lab)
    } else {
      if (m == "ref_label") validate(need(!is.null(cells$ref_label), no_ref_msg))
      g   <- cells[[m]]
      pal <- switch(m,
                    donor      = setNames(donor_cols[seq_len(nlevels(g))], levels(g)),
                    condition  = cond_cols,
                    wnv_status = wnv_cols,
                    setNames(scales::hue_pal()(nlevels(g)), levels(g)))
      p <- share_plot(cl, g[sel], g[ref], pal, ref_name)
      title <- sprintf("%s share %s; first bar = %s",
                       switch(m, donor = "Donor", condition = "Condition", wnv_status = "WNV status",
                              ref_label = paste(d$ref_name, "label")),
                       what, ref_of)
    }
    p + labs(title = title, x = "Cluster") +
      theme_classic(base_size = 12) +
      theme(axis.text = element_text(colour = "black"), legend.position = "right")
  })

  # ---- Cluster markers ----
  # clusters of view(): marks, notes and the marker table are those of view()$col
  observeEvent(view(), {
    rows <- view()$rows
    keep <- if (isTRUE(input$mk_cluster %in% rows)) input$mk_cluster else rows[1]
    updateSelectInput(session, "mk_cluster", choices = rows, selected = keep)
  })

  mk_index <- reactive({
    req(input$mk_cluster %in% view()$rows)
    match(input$mk_cluster, levels(ad()$cells[[view()$col]]))
  })

  observeEvent(list(input$mk_cluster, view(), import_n()), {
    req(input$mk_cluster %in% view()$rows)
    updateTextInput(session, "mk_note", value = labels_at(view()$col)$label_note[mk_index()])
  })

  output$mk_cluster_info <- renderUI({
    req(ad())
    v <- view()
    i <- mk_index()
    m <- marks_at(v$col)
    l <- labels_at(v$col)
    z <- zoom()
    n <- sum(ad()$cells[[v$col]] == m$cluster[i])
    pieces <- marked_pieces_at(v$col)[i]
    tags$p(class = "mb-1",
           tags$b(sprintf("Cluster %s at resolution %s: %s cells%s.", m$cluster[i], v$key, format(n, big.mark = ","),
                          if (is.null(z$split)) "" else
                            sprintf(" (%s in cluster %s at resolution %s)",
                                    format(sum(z$in_par & ad()$cells[[v$col]] == m$cluster[i]), big.mark = ","),
                                    z$cluster, res_key()))),
           sprintf(" Cell type: %s.", if (l$cell_type[i] == "") "none yet" else l$cell_type[i]),
           sprintf(" Mark: %s.", if (m$qc_mark[i] == "") "none" else m$qc_mark[i]),
           if (m$qc_note[i] != "") sprintf(" QC note: %s.", m$qc_note[i]),
           if (pieces != "") sprintf(" Marked pieces: %s.", pieces))
  })

  set_mk_mark <- function(value) {
    i <- mk_index()
    m <- marks_at(view()$col)
    m$qc_mark[i] <- value
    m$parents[i] <- ""
    update_marks(view()$col, m)
  }
  observeEvent(input$mk_susp,  set_mk_mark("Needs Removed"))
  observeEvent(input$mk_inv,   set_mk_mark("Investigate Further"))
  observeEvent(input$mk_clear, set_mk_mark(""))
  observeEvent(input$mk_note_set, {
    i <- mk_index()
    l <- labels_at(view()$col)
    l$label_note[i] <- input$mk_note
    update_labels(view()$col, l)
    DT::replaceData(label_proxy, label_data(l), rownames = FALSE, resetPaging = FALSE, clearSelection = "all")
  })
  output$mk_status <- renderText(mark_status())

  mk <- reactive({
    d <- ad()
    validate(need(d, "Load a dataset on the Data tab first."),
             need(d$markers, "This dataset has no marker tables (markers.qs2); run prep section 3."))
    req(input$mk_cluster %in% view()$rows)
    pct_min <- if (is.na(input$mk_pct)) 0 else input$mk_pct
    fc_min  <- if (is.na(input$mk_fc)) 0 else input$mk_fc
    tab <- d$markers[[view()$key]]
    fc  <- if (isTRUE(input$mk_pos)) tab$avg_log2FC else abs(tab$avg_log2FC)
    tab <- tab[which(tab$cluster == input$mk_cluster & 100 * tab$pct_in >= pct_min & fc >= fc_min), ]
    tab <- tab[order(-tab$avg_log2FC), ]
    data.frame(Gene            = tab$gene,
               `avg log2FC`    = round(tab$avg_log2FC, 2),
               `% in cluster`  = round(100 * tab$pct_in, 1),
               `% other cells` = round(100 * tab$pct_out, 1),
               `adj. p`        = signif(tab$p_val_adj, 2),
               check.names = FALSE)
  })

  output$mk_table <- DT::renderDT({
    DT::datatable(mk(), rownames = FALSE, selection = "single",
                  options = list(pageLength = 100, lengthChange = FALSE))
  })

  observeEvent(input$mk_table_rows_selected, {
    g <- mk()$Gene[input$mk_table_rows_selected]
    updateSelectizeInput(session, "gene", choices = ad()$gene_files$gene, selected = g, server = TRUE)
    nav_select("main", "Genes")
  })

  # ---- Labels table ----
  # rows = view()$rows at resolution column view()$col
  # HNOCA draft label per listed cluster, with the score and runner-up at the deepest level reached
  hnoca_table <- reactive({
    v <- view()
    h <- ad()$hnoca[[v$key]]
    if (is.null(h)) return(NULL)
    hnoca_deepest(h, v$rows)
  })

  # HNOCA draft labels rerun without marked cells, for the listed clusters
  hnoca_excluded <- reactive({
    d <- ad()
    v <- view()
    validate(need(d$hnoca_hierarchy, "This dataset has no HNOCA hierarchy; rerun prep section 4."))
    keep <- cell_marks() == "None"
    cl   <- droplevels(d$cells[[v$col]][keep])
    h <- withProgress(message = "Rerunning HNOCA labels without marked cells", {
      snapseed_annotate(hnoca_expr(d, keep), cl, d$hnoca_hierarchy)
    })
    hnoca_deepest(h, v$rows)
  })

  # label table contents for the given labels l (all clusters at view()$col)
  label_data <- function(l) {
    v   <- view()
    all <- levels(ad()$cells[[v$col]])
    i   <- match(v$rows, all)
    q <- cluster_qc(ad()$cells, ad()$cells[[v$col]])[i, ]
    m <- marks_at(v$col)[i, ]
    l <- l[i, ]
    h <- hnoca_table()
    blank <- rep("", nrow(q))
    tab <- data.frame(Cluster       = q$cluster,
                      `Cell type`   = l$cell_type,
                      `Annotation note` = l$label_note,
                      `HNOCA label` = if (is.null(h)) blank else pretty_label(h$label),
                      `HNOCA score` = if (is.null(h)) NA else round(h$score, 2),
                      check.names = FALSE)
    if (isTRUE(input$hnoca_exclude)) {
      hx <- hnoca_excluded()
      tab[["HNOCA label (marked excluded)"]] <- pretty_label(hx$label)
      tab[["HNOCA score (marked excluded)"]] <- round(hx$score, 2)
    }
    cbind(tab, data.frame(`HNOCA runner-up` = if (is.null(h)) blank else pretty_label(h$runner_up),
                          `HNOCA path`      = if (is.null(h)) blank else h$path,
                          Cells             = q$cells,
                          `QC mark`         = m$qc_mark,
                          `Marked pieces`   = marked_pieces_at(v$col)[i],
                          `% doublet`       = round(q$pct_doublet, 1),
                          `Median % mito`   = round(q$median_mito, 2),
                          `% infected (WNV samples)` = round(q$pct_infected, 1),
                          check.names = FALSE))
  }

  # rebuilt when the resolution, marks, QC values or HNOCA option change, or a results file is
  # loaded; typed labels are shown in place by the table, and button edits update it through the
  # proxy, so labels do not rebuild it
  output$label_table <- DT::renderDT({
    validate(need(ad(), "Load a dataset on the Data tab first."))
    import_n()
    tab <- label_data(isolate(labels_at(view()$col)))
    DT::datatable(tab, rownames = FALSE, selection = "multiple",
                  editable = list(target = "cell", disable = list(columns = setdiff(seq_len(ncol(tab)) - 1, c(1, 2)))),
                  options = list(dom = "t", pageLength = -1)) |>
      DT::formatStyle("QC mark", target = "row",
                      backgroundColor = DT::styleEqual(c("Needs Removed", "Investigate Further"),
                                                       c("#fde3d3", "#e8dcf7")))
  })
  label_proxy <- DT::dataTableProxy("label_table")

  observeEvent(input$label_table_cell_edit, {
    e <- input$label_table_cell_edit
    v <- view()
    l <- labels_at(v$col)
    i <- match(v$rows[e$row], l$cluster)
    if (e$col == 1) l$cell_type[i]  <- trimws(as.character(e$value))
    if (e$col == 2) l$label_note[i] <- as.character(e$value)
    update_labels(v$col, l)
  })

  # ---- Label buttons ----
  label_rows <- function() {
    sel <- input$label_table_rows_selected
    if (length(sel) == 0) showNotification("Select one or more clusters in the table first.", type = "warning")
    sel
  }
  set_cell_types <- function(sel, values) {
    v <- view()
    l <- labels_at(v$col)
    l$cell_type[match(v$rows[sel], l$cluster)] <- values
    update_labels(v$col, l)
    DT::replaceData(label_proxy, label_data(l), rownames = FALSE, resetPaging = FALSE, clearSelection = "all")
  }
  observeEvent(input$label_apply, {
    sel <- label_rows()
    req(length(sel) > 0)
    pick <- trimws(if (is.null(input$label_pick)) "" else input$label_pick)
    if (pick == "") {
      showNotification("Pick or type a cell type first.", type = "warning")
      return()
    }
    set_cell_types(sel, pick)
  })
  observeEvent(input$label_hnoca, {
    sel <- label_rows()
    req(length(sel) > 0, hnoca_table())
    set_cell_types(sel, pretty_label(hnoca_table()$label[sel]))
  })
  observeEvent(input$label_clear, {
    sel <- label_rows()
    req(length(sel) > 0)
    set_cell_types(sel, "")
  })

  # cell-type choices: names already used at any resolution plus the starter-panel cell types
  observe({
    d <- ad()
    req(d)
    used <- unlist(lapply(d$res_cols, function(col) labels_at(col)$cell_type))
    updateSelectizeInput(session, "label_pick",
                         choices  = sort(unique(c(used[used != ""], unique(d$panel$cell_type)))),
                         selected = isolate(input$label_pick))
  })

  # ---- Marker panel ----
  # genes from the pasted list, or from the chosen starter-panel cell types
  panel_genes <- eventReactive(list(input$panel_go, ad()), {
    d <- ad()
    req(d)
    txt    <- if (is.null(input$panel_genes)) "" else input$panel_genes
    pasted <- unique(trimws(unlist(strsplit(txt, "[,;\\s]+", perl = TRUE))))
    pasted <- pasted[pasted != ""]
    pg <- if (length(pasted) > 0) {
      data.frame(cell_type = "Pasted genes", gene = pasted)
    } else {
      types <- if (length(input$panel_types) > 0) input$panel_types else panel_default_types(d)
      d$panel[d$panel$cell_type %in% types, c("cell_type", "gene")]
    }
    pg <- pg[!duplicated(pg$gene), ]
    list(found = pg[pg$gene %in% d$gene_files$gene, ], missing = setdiff(pg$gene, d$gene_files$gene))
  }, ignoreNULL = FALSE)

  output$panel_missing <- renderUI({
    miss <- panel_genes()$missing
    if (length(miss) > 0) helpText(paste("Not in this dataset:", paste(miss, collapse = ", ")))
  })

  # per cluster and gene: log1p(mean of counts / host counts x scale factor) and % of cells with
  # counts > 0; when a zoomed cluster is split, rows = its pieces (their cells inside the cluster)
  output$dotplot <- renderPlot({
    validate(need(ad(), "Load a dataset on the Data tab first."))
    pg <- panel_genes()$found
    validate(need(nrow(pg) > 0, "No panel genes found in this dataset."))
    keep <- keep_cells()
    z    <- zoom()
    if (!is.null(z$split)) {
      piece <- zoom_piece(z, length(keep))
      sel   <- keep & piece %in% z$split$pieces
      cl    <- droplevels(factor(piece[sel], levels = z$split$pieces))
      what  <- sprintf("Cluster %s (resolution %s) by cluster at resolution %s", z$cluster, res_key(), z$split$key)
    } else {
      sel  <- keep
      cl   <- droplevels(clusters()[keep])
      what <- sprintf("Resolution %s", res_key())
    }
    validate(need(nlevels(cl) > 0, "No cells shown."))
    n_k   <- tabulate(cl, nbins = nlevels(cl))
    genes <- pg$gene
    avg <- pct <- matrix(0, length(genes), nlevels(cl), dimnames = list(genes, levels(cl)))
    for (g in genes) {
      v <- read_expr(ad(), g)[sel]
      avg[g, ] <- log1p(as.vector(rowsum(expm1(v), cl, reorder = TRUE)) / n_k)
      pct[g, ] <- as.vector(rowsum(as.numeric(v > 0), cl, reorder = TRUE)) / n_k
    }
    z <- t(scale(t(avg)))
    z[is.na(z)] <- 0
    z <- pmin(pmax(z, -2.5), 2.5)

    d <- data.frame(pg[rep(seq_len(nrow(pg)), each = ncol(z)), ],
                    cluster = factor(rep(colnames(z), nrow(pg)), levels = rev(colnames(z))))
    d$scaled    <- z[cbind(d$gene, as.character(d$cluster))]
    d$pct       <- 100 * pct[cbind(d$gene, as.character(d$cluster))]
    d$gene      <- factor(d$gene, levels = genes)
    d$cell_type <- factor(d$cell_type, levels = unique(pg$cell_type))

    ggplot(d, aes(gene, cluster)) +
      geom_point(aes(size = pct, colour = scaled)) +
      scale_size_area(max_size = 6, name = "% expressing") +
      scale_colour_gradientn(colours = expr_cols[-1], name = "Scaled\nmean") +
      facet_grid(. ~ cell_type, scales = "free_x", space = "free_x") +
      labs(title = sprintf("%s; color = mean expression scaled across clusters%s", what,
                           if (isTRUE(input$hide_marked)) "; Needs Removed cells hidden" else ""),
           x = NULL, y = "Cluster") +
      theme_bw(base_size = 11) +
      theme(axis.text.x      = element_text(angle = 90, hjust = 1, vjust = 0.5, colour = "black"),
            axis.text.y      = element_text(colour = "black"),
            strip.text.x     = element_text(angle = 90, hjust = 0, size = 8),
            strip.background = element_blank(),
            panel.spacing    = unit(2, "pt"))
  })
}

shinyApp(ui, server)
