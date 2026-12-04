# Settings for prep/prepare_app_data.R: msu_15929 (10x Flex v2, human brain organoids, WNV).

cfg <- list(
  dataset        = "msu_15929",

  # ---- Input and output ----
  input_file     = "c:/Suthar Lab/repos/10X_flex/analysis/msu_15929/data/intermediate/5_harmony/v02_res0.8/harmony_object.qs2",
  output_dir     = here::here("data", "msu_15929"),
  # gene-ordered copy of the counts (BPCells, row-major); NULL = build one from the object
  gene_ordered_counts = "c:/Suthar Lab/repos/10X_flex/analysis/msu_15929/data/intermediate/6_annotation/v02_res0.8/counts_by_gene",
  # marker tables from an earlier run, reused where cluster sizes match; NULL = compute all
  markers_from   = "c:/Suthar Lab/repos/10X_flex/analysis/msu_15929/data/intermediate/6_annotation/v02_res0.8/markers_all.qs2",

  # ---- Genes and embeddings ----
  exclude_genes  = "^WNV",               # left out of markers and draft labels
  umap           = "umap",               # reduction used for the UMAP
  cluster_cols   = "^RNA_snn_res\\.",    # metadata columns with Leiden clusters
  default_res    = 0.2,                  # resolution the app opens at

  # ---- Metadata columns ----
  sample_col     = "sample_id",
  donor_col      = "donor",
  strain_col     = "strain",
  time_col       = "time_h",
  wnv_status_col = "wnv_status",
  doublet_col    = "df_doublet",
  mito_col       = "percent.mt",

  # ---- References ----
  reference_yaml = here::here("references", "hnoca", "Data_S1_snapseed_markers.yaml"),
  marker_panel   = here::here("references", "marker_panels", "organoid_starter.csv"),
  panel_default  = c("Neural progenitor", "Intermediate progenitor", "Neuron",
                     "Excitatory neuron", "Inhibitory neuron", "Astrocyte")   # cell types shown first in the dot plot
)
