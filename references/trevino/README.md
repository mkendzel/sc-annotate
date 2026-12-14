# Trevino et al. 2021 reference

Trevino AE et al. (2021) Chromatin and gene-regulatory dynamics of the developing human cerebral cortex at single-cell resolution. Cell 184:5053-5069. GEO GSE162170 (scRNA-seq, post-conception weeks 16-24).

`cluster_labels.csv`: label per reference cluster (`seurat_clusters` in `GSE162170_rna_cell_metadata.txt.gz`), names as in Fig. 1F; GluN1-8 merged into GluN. Clusters with no label are left out of the reference.

The GEO files (`GSE162170_rna_counts.tsv.gz`, `GSE162170_rna_cell_metadata.txt.gz`) are downloaded by `prep/reference_labels.R` into `data/references/trevino/` (not tracked).
