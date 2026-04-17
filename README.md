
<!-- README.Rmd generates README.pdf. Edit here to change that file -->

#### Project Description

- Repo that holds a Quantile Random Forest pipeline for predicting the
  transmission regime of RVFV across Africa
- For a walkthrough on the coding pipeline see
  docs/REMIT_Code_Walkthrough.docx
- For metadata on all of the data files used in this project see
  docs/metadata.xlsx
- Note: the main covariate stack for this project comes from openRVFcast
  (<https://github.com/One-Health-Research-Consulting/open-rvfcast>)

#### Data Notes

- All csv and Rds files needed to run the pipeline are available in
  `data/` (apart from `REMIT_data.parquet` – see note below)
- The 160mb covariate stack `REMIT_data.parquet` file is not here in
  this repo. It currently lives in a private drive but will be moved to
  a publicly accessible location at time of publication. For now message
  me for these data.

#### Repository Structure and Reproducibility

- `data/` data (empirical and/or saved simulated)
- `R/` functions used in this analysis
- `scr/` R scripts that may or may not be in functions that are used
  slightly apart from the targets pipeline. Mostly for making figures
  for presentations and writeups
- `docs/` place for documentation
- `outputs/` contains output data files and figures
- `presentations/` place to house slide decks associated with this work
- `renv`/\` package control stuff
- `www`/\` files for the app index.html (see notes on the “Prediction
  Viewer” in docs/REMIT_Code_Walkthrough.docx)
- This project uses the `targets` package to create its analysis
  pipeline. The steps are defined in the `_targets.R` file and the
  workflow can be executed by running `targets::tar_make()`.
