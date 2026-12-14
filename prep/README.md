# Preparing a dataset

`prepare_app_data.R` builds the data folder the app reads (`app_data.qs2`, `markers.qs2`, `genes/`) from a Harmony-integrated Seurat object, using a settings file in `configs/`. Send that folder to the collaborator; it is not part of the app download.

`gruffi_stress.R` scores stressed cells with Gruffi (Vertesy et al. 2022, EMBO J).

`reference_labels.R` labels every cell by label transfer from the Trevino et al. 2021 fetal cortex reference (`references/trevino/`; GEO files downloaded on first run) and writes `reference_labels.qs2`, for the app's reference label colours.

Prep scripts use their own package library (`renv.lock`, started from the 10X_flex lockfile). Start R in this `prep/` folder so it loads; from the repo root, run `renv::load("prep")` first. First time on a new computer: `renv::restore()`.
