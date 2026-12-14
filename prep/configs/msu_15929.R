# Settings for prep/prepare_app_data.R: msu_15929 (10x Flex v2, human brain organoids, WNV).

cfg <- list(
  dataset        = "msu_15929",

  # ---- Input and output ----
  # Harmony object from 10X_flex 5_harmony/v02_res0.8; its counts/ folder must sit next to it
  input_file     = here::here("data", "inputs", "msu_15929", "harmony_object.qs2"),
  output_dir     = here::here("data", "msu_15929"),
  # gene-ordered copy of the counts (BPCells, row-major); NULL = build one from the object
  gene_ordered_counts = NULL,
  # marker tables from an earlier run (10X_flex 6_annotation/v02_res0.8), reused where cluster
  # sizes match; NULL = compute all
  markers_from   = here::here("data", "inputs", "msu_15929", "markers_all.qs2"),

  # ---- Genes and embeddings ----
  exclude_genes  = "^WNV",               # left out of markers and draft labels
  umap           = "umap",               # reduction used for the UMAP
  cluster_cols   = "^RNA_snn_res\\.",    # metadata columns with Leiden clusters
  default_res    = 0.4,                  # resolution the app opens at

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
                     "Excitatory neuron", "Inhibitory neuron", "Astrocyte"),  # cell types shown first in the dot plot

  # ---- Reference labels (prep/reference_labels.R) ----
  reference_labels = list(
    name          = "Trevino et al. 2021",
    geo_dir       = here::here("data", "references", "trevino"),                # GEO GSE162170 files, downloaded when missing
    cluster_map   = here::here("references", "trevino", "cluster_labels.csv"),  # label per reference cluster
    probe_set     = here::here("references", "probe_sets", "msu_15929_probe_set.csv"),  # Ensembl ID per gene symbol
    singlets_only = TRUE,   # TRUE = reference cells called Doublet by the authors are left out
    nfeatures     = 2000,   # reference variable genes used for PCA and anchors
    dims          = 30      # reference PCs used for anchors and label transfer
  )
)
