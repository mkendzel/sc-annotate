# Marker explorer for the msu_15929 Harmony clusters.
# Reads data/intermediate/6_annotation/<folder>/app_data.qs2 and gene expression from
# counts_by_gene/ (both written by scripts/6_Annotation.R). Cluster labels typed in the Labels
# tab are saved to results/6_annotation/cluster_labels_res<r>.csv.
# Run: shiny::runApp(here::here("analysis/msu_15929/app/marker_explorer"), launch.browser = TRUE)

library(shiny)
library(bslib)
library(ggplot2)
library(BPCells)

source(here::here("R/plot_umap.R"))
source(here::here("analysis/msu_15929/scripts/0_config.R"))

# ---- Settings ----
an_folder <- "v02_res0.8"   # 6_annotation folder used as input
an_dir    <- getOption("explorer.an_dir", file.path(dir_int, "6_annotation", an_folder))
label_dir <- getOption("explorer.label_dir", ensure_dir(dir_res, "6_annotation"))

# ---- Data ----
app_file <- file.path(an_dir, "app_data.qs2")
if (!file.exists(app_file)) stop("Missing ", app_file, "; run scripts/6_Annotation.R first")
ad        <- qs2::qs_read(app_file, nthreads = 8)
cg        <- open_matrix_dir(file.path(an_dir, ad$gene_dir))
cells     <- ad$cells
all_genes <- rownames(cg)

n_clust     <- vapply(ad$res_cols, function(r) nlevels(cells[[r]]), integer(1))
res_choices <- setNames(ad$res_cols, sprintf("%s (%d clusters)", ad$res_vals, n_clust))
res_default <- if ("RNA_snn_res.0.4" %in% ad$res_cols) "RNA_snn_res.0.4" else ad$res_cols[1]

set.seed(1234)
draw_order <- sample(nrow(cells))

cat3      <- c("#257de0", "#f47230", "#00b894")
cond_cols <- c("Mock" = "#9c9c9c", "ROV 12 h" = "#f8b48c", "ROV 24 h" = "#f47230", "ROV 48 h" = "#b5470f",
               "TX 12 h" = "#9dc8f7", "TX 24 h" = "#257de0", "TX 48 h" = "#0e3d7e")
expr_cols <- c("#e3e3e3", "#9dc8f7", "#338ced", "#1b64be", "#0e3d7e")

# ---- Expression helpers ----
# normalized expression = counts / host counts x scale factor, genes x cells dgCMatrix
read_genes <- function(genes) {
  m <- as(cg[genes, ], "dgCMatrix")
  col_of_x <- rep(seq_len(ncol(m)), diff(m@p))
  m@x <- m@x * (ad$scale_factor / cells$host_counts)[col_of_x]
  m[genes, , drop = FALSE]
}

# log1p(normalized expression) of one gene per cell; the last 30 genes are kept in memory
gene_cache <- new.env()
read_gene <- function(g) {
  if (!is.null(gene_cache[[g]])) return(gene_cache[[g]])
  v <- log1p(as.numeric(read_genes(g)[1, ]))
  if (length(ls(gene_cache)) >= 30) rm(list = ls(gene_cache)[1], envir = gene_cache)
  assign(g, v, envir = gene_cache)
  v
}

# per cluster: log1p(mean normalized expression) and share of cells with counts > 0
cluster_stats <- function(m, cl) {
  memb <- Matrix::sparseMatrix(i = seq_along(cl), j = as.integer(cl), x = 1,
                               dims = c(length(cl), nlevels(cl)))
  n_k  <- Matrix::colSums(memb)
  avg  <- log1p(as.matrix(m %*% memb) / rep(n_k, each = nrow(m)))
  pct  <- as.matrix((m > 0) %*% memb) / rep(n_k, each = nrow(m))
  dimnames(avg) <- dimnames(pct) <- list(rownames(m), levels(cl))
  list(avg = avg, pct = pct)
}

# median UMAP position of each group, for labels
group_centers <- function(g) {
  d <- data.frame(x = cells$x, y = cells$y, g = g)
  aggregate(cbind(x, y) ~ g, data = d, FUN = median)
}

# ---- Labels table ----
# summary + HNOCA draft label per cluster, with cell_type and notes from a saved file
labels_path <- function(key) file.path(label_dir, sprintf("cluster_labels_res%s.csv", key))
base_labels <- function(key) {
  s <- ad$summaries[[key]]
  h <- ad$hnoca[[key]]
  h <- h[match(s$cluster, h$cluster), ]
  score_cols <- grep("^score\\d+$", names(h), value = TRUE)
  tab <- data.frame(
    cluster        = s$cluster,
    cell_type      = "",
    notes          = "",
    hnoca_label    = h$label,
    hnoca_path     = h$path,
    hnoca_score    = round(apply(h[, score_cols, drop = FALSE], 1, function(v) utils::tail(v[!is.na(v)], 1)), 2),
    hnoca_runner_up = h$runner_up1,
    cells          = s$cells,
    pct_D1         = round(s$pct_D1, 1),
    pct_D2         = round(s$pct_D2, 1),
    pct_D3         = round(s$pct_D3, 1),
    pct_doublet    = round(s$pct_doublet, 1),
    pct_infected   = round(s$pct_infected, 1),
    median_host_counts = s$median_host_counts,
    median_genes   = s$median_genes,
    median_mito    = round(s$median_mito, 2)
  )
  f <- labels_path(key)
  if (file.exists(f)) {
    saved <- read.csv(f, colClasses = "character")
    i <- match(tab$cluster, saved$cluster)
    tab$cell_type <- ifelse(is.na(i), "", saved$cell_type[i])
    tab$notes     <- ifelse(is.na(i), "", saved$notes[i])
  }
  tab[order(as.integer(tab$cluster)), ]
}

# ---- UI ----
ui <- page_sidebar(
  title = "msu_15929 marker explorer",
  theme = bs_theme(version = 5),
  sidebar = sidebar(
    width = 300,
    selectInput("res", "Cluster resolution", choices = res_choices, selected = res_default),
    selectInput("color_by", "Colour UMAP by",
                choices = c("Cluster" = "cluster", "HNOCA draft label" = "hnoca",
                            "Your labels" = "labels", "Donor" = "donor", "Condition" = "condition",
                            "WNV status" = "wnv_status", "Doublet flag" = "doublet")),
    selectizeInput("gene", "Gene", choices = NULL),
    helpText("Expression = log1p(counts / host counts x 10,000), all 484k cells.")
  ),
  navset_card_tab(
    id = "tabs",
    nav_panel(
      "UMAP",
      layout_columns(col_widths = c(6, 6),
                     plotOutput("umap_groups", height = "560px"),
                     plotOutput("umap_gene", height = "560px")),
      plotOutput("violin", height = "300px")
    ),
    nav_panel(
      "Marker panel",
      layout_sidebar(
        sidebar = sidebar(
          width = 300,
          selectInput("panel_types", "Starter panel cell types",
                      choices = unique(ad$panel$cell_type), selected = unique(ad$panel$cell_type),
                      multiple = TRUE),
          textAreaInput("panel_genes", "Or paste genes (replaces the panel)", rows = 6,
                        placeholder = "SOX2, PAX6, EOMES, ..."),
          actionButton("panel_go", "Update dot plot", class = "btn-primary"),
          uiOutput("panel_missing")
        ),
        plotOutput("dotplot", height = "760px")
      )
    ),
    nav_panel(
      "Cluster markers",
      layout_columns(col_widths = c(3, 3, 3, 3),
                     selectInput("mk_cluster", "Cluster", choices = NULL),
                     numericInput("mk_pct", "Min % of cluster expressing", 10, min = 0, max = 100, step = 5),
                     numericInput("mk_fc", "Min avg log2FC", 0.25, step = 0.25),
                     checkboxInput("mk_pos", "Positive markers only", TRUE)),
      DT::DTOutput("mk_table"),
      helpText("Click a row to plot that gene on the UMAP tab.")
    ),
    nav_panel(
      "Labels",
      layout_columns(col_widths = c(3, 9),
                     actionButton("save_labels", "Save labels", class = "btn-primary"),
                     textOutput("save_status")),
      helpText("Double-click a cell in cell_type or notes to edit. Labels are saved per resolution."),
      DT::DTOutput("label_table")
    )
  )
)

# ---- Server ----
server <- function(input, output, session) {
  updateSelectizeInput(session, "gene", choices = all_genes, selected = "SOX2", server = TRUE)

  res_key  <- reactive(sub("^RNA_snn_res\\.", "", input$res))
  clusters <- reactive(cells[[input$res]])

  # ---- Labels ----
  labels <- reactiveVal(NULL)

  observeEvent(input$res, {
    updateSelectInput(session, "mk_cluster", choices = levels(clusters()))
    labels(base_labels(res_key()))
  })

  output$label_table <- DT::renderDT({
    tab <- labels()
    req(tab)
    DT::datatable(tab, rownames = FALSE, selection = "none",
                  editable = list(target = "cell",
                                  disable = list(columns = setdiff(seq_len(ncol(tab)) - 1, c(1, 2)))),
                  options = list(pageLength = 50, scrollX = TRUE))
  })

  observeEvent(input$label_table_cell_edit, {
    labels(DT::editData(labels(), input$label_table_cell_edit, rownames = FALSE))
  })

  observeEvent(input$save_labels, {
    f <- labels_path(res_key())
    write.csv(labels(), f, row.names = FALSE)
    output$save_status <- renderText(sprintf("Saved %s at %s", basename(f), format(Sys.time(), "%H:%M:%S")))
  })

  # ---- UMAP coloured by groups ----
  group_values <- reactive({
    cl <- clusters()
    switch(input$color_by,
           cluster    = cl,
           hnoca      = {
             h <- ad$hnoca[[res_key()]]
             factor(h$label[match(cl, h$cluster)])
           },
           labels     = {
             lab <- labels()
             v <- lab$cell_type[match(cl, lab$cluster)]
             v[is.na(v) | v == ""] <- "(no label)"
             factor(v)
           },
           donor      = cells$donor,
           condition  = cells$condition,
           wnv_status = cells$wnv_status,
           doublet    = factor(ifelse(cells$doublet, "Doublet", "Singlet"), levels = c("Singlet", "Doublet")))
  })

  output$umap_groups <- renderPlot({
    g   <- group_values()
    d   <- data.frame(x = cells$x, y = cells$y, g = g)[draw_order, ]
    pal <- switch(input$color_by,
                  donor      = setNames(cat3, levels(g)),
                  wnv_status = c(mock = "#00b894", bystander = "#f47230", infected = "#257de0"),
                  condition  = cond_cols,
                  doublet    = c(Singlet = "#e3e3e3", Doublet = "#257de0"),
                  setNames(scales::hue_pal()(nlevels(g)), levels(g)))
    if (input$color_by == "doublet") d <- d[order(d$g), ]

    lab <- group_centers(clusters())
    p <- ggplot(d, aes(x, y)) +
      umap_points(aes(colour = g), pointsize = 0.8, pixels = c(900, 900)) +
      scale_colour_manual(values = pal, name = NULL) +
      geom_label(data = lab, aes(x, y, label = g), inherit.aes = FALSE, size = 3, linewidth = 0,
                 fill = scales::alpha("white", 0.7), label.padding = unit(0.1, "lines")) +
      labs(title = sprintf("Resolution %s; labels = cluster numbers", res_key())) +
      theme_umap(base_size = 12) +
      theme(legend.position = "right")
    if (input$color_by == "cluster") {
      p + guides(colour = "none")
    } else {
      p + guides(colour = guide_legend(override.aes = list(size = 3)))
    }
  })

  # ---- Gene on the UMAP and by cluster ----
  gene_vals <- reactive({
    req(input$gene)
    read_gene(input$gene)
  })

  output$umap_gene <- renderPlot({
    v   <- gene_vals()
    d   <- data.frame(x = cells$x, y = cells$y, v = v)[order(v), ]
    top <- if (any(v > 0)) stats::quantile(v[v > 0], 0.99, names = FALSE) else 1
    ggplot(d, aes(x, y)) +
      umap_points(aes(colour = v), pointsize = 0.8, pixels = c(900, 900)) +
      scale_colour_gradientn(colours = expr_cols, limits = c(0, top), oob = scales::squish,
                             name = "log1p\nexpr") +
      labs(title = sprintf("%s: expressed in %.1f%% of cells", input$gene, 100 * mean(v > 0))) +
      theme_umap(base_size = 12) +
      theme(legend.position = "right")
  })

  output$violin <- renderPlot({
    v  <- gene_vals()
    cl <- clusters()
    pct <- tapply(v > 0, cl, mean)
    lab <- data.frame(cluster = names(pct), y = max(v) * 1.05, txt = sprintf("%.0f%%", 100 * pct))
    ggplot(data.frame(cluster = cl, v = v), aes(cluster, v)) +
      geom_violin(scale = "width", fill = "#84b9f3", colour = NA) +
      stat_summary(fun = mean, geom = "point", size = 1.5, colour = "#0e3d7e") +
      geom_text(data = lab, aes(cluster, y, label = txt), size = 3, colour = "#666666") +
      labs(title = sprintf("%s by cluster (dot = mean; text = %% of cells expressing)", input$gene),
           x = "Cluster", y = "log1p expr") +
      theme_classic(base_size = 12) +
      theme(axis.text = element_text(colour = "black"))
  })

  # ---- Marker panel dot plot ----
  panel_genes <- eventReactive(input$panel_go, {
    pasted <- unique(trimws(unlist(strsplit(input$panel_genes, "[,;\\s]+", perl = TRUE))))
    pasted <- pasted[pasted != ""]
    pg <- if (length(pasted) > 0) {
      data.frame(cell_type = "Pasted genes", gene = pasted)
    } else {
      ad$panel[ad$panel$cell_type %in% input$panel_types, c("cell_type", "gene")]
    }
    list(found = pg[pg$gene %in% all_genes, ], missing = setdiff(pg$gene, all_genes))
  }, ignoreNULL = FALSE)

  output$panel_missing <- renderUI({
    miss <- panel_genes()$missing
    if (length(miss) > 0) helpText(paste("Not in the panel:", paste(miss, collapse = ", ")))
  })

  output$dotplot <- renderPlot({
    pg <- panel_genes()$found
    req(nrow(pg) > 0)
    st <- cluster_stats(read_genes(unique(pg$gene)), clusters())
    z  <- t(scale(t(st$avg)))
    z[is.na(z)] <- 0
    z  <- pmin(pmax(z, -2.5), 2.5)
    d  <- data.frame(pg[rep(seq_len(nrow(pg)), each = ncol(z)), ],
                     cluster = factor(rep(colnames(z), nrow(pg)), levels = rev(colnames(z))))
    d$scaled <- z[cbind(d$gene, as.character(d$cluster))]
    d$pct    <- 100 * st$pct[cbind(d$gene, as.character(d$cluster))]
    d$gene   <- factor(d$gene, levels = unique(pg$gene))
    d$cell_type <- factor(d$cell_type, levels = unique(pg$cell_type))

    ggplot(d, aes(gene, cluster)) +
      geom_point(aes(size = pct, colour = scaled)) +
      scale_size_area(max_size = 6, name = "% expressing") +
      scale_colour_gradientn(colours = expr_cols[-1], name = "Scaled\nmean") +
      facet_grid(. ~ cell_type, scales = "free_x", space = "free_x") +
      labs(title = sprintf("Resolution %s; colour = mean expression scaled across clusters", res_key()),
           x = NULL, y = "Cluster") +
      theme_bw(base_size = 11) +
      theme(axis.text.x  = element_text(angle = 90, hjust = 1, vjust = 0.5, colour = "black"),
            axis.text.y  = element_text(colour = "black"),
            strip.text.x = element_text(angle = 90, hjust = 0, size = 8),
            strip.background = element_blank(),
            panel.spacing = unit(2, "pt"))
  })

  # ---- Cluster markers ----
  mk <- reactive({
    req(input$mk_cluster)
    tab <- ad$markers[[res_key()]]
    tab <- tab[tab$cluster == input$mk_cluster & 100 * tab$pct_in >= input$mk_pct, ]
    tab <- if (input$mk_pos) tab[tab$avg_log2FC >= input$mk_fc, ] else tab[abs(tab$avg_log2FC) >= input$mk_fc, ]
    tab <- tab[order(-tab$avg_log2FC), ]
    data.frame(gene       = tab$gene,
               avg_log2FC = round(tab$avg_log2FC, 2),
               pct_in     = round(100 * tab$pct_in, 1),
               pct_out    = round(100 * tab$pct_out, 1),
               p_val_adj  = signif(tab$p_val_adj, 2))
  })

  output$mk_table <- DT::renderDT({
    DT::datatable(mk(), rownames = FALSE, selection = "single",
                  options = list(pageLength = 25, scrollX = TRUE))
  })

  observeEvent(input$mk_table_rows_selected, {
    g <- mk()$gene[input$mk_table_rows_selected]
    updateSelectizeInput(session, "gene", choices = all_genes, selected = g, server = TRUE)
    nav_select("tabs", "UMAP")
  })
}

shinyApp(ui, server)
