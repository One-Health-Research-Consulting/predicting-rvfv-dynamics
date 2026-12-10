
<!-- README.Rmd generates README.pdf. Edit here to change that file -->

# Beyond Epidemic and Inter-Epidemic: A Broad Spectrum of Rift Valley Fever Dynamics Across Africa

<!-- badges: start -->

[![License (for code):
MIT](https://img.shields.io/badge/License%20(for%20code)-MIT-green.svg)](https://opensource.org/licenses/MIT)
[![License:
CC0-1.0](https://img.shields.io/badge/License%20(for%20data)-CC0_1.0-lightgrey.svg)](http://creativecommons.org/publicdomain/zero/1.0/)
[![License:
CC-BY-4.0](https://img.shields.io/badge/License%20(for%20text)-CC_BY_4.0-blue.svg)](http://creativecommons.org/publicdomain/zero/1.0/)
<!-- badges: end -->

#### Publication Details

- The manuscript associated with this repository was submitted to Nature
  Communications on December 10, 2026.

#### Data Notes

- The primary data file (seroprevalence_data.csv) needed to run this
  analysis can be found in a Zenodo archive. This Zenodo archive will be
  made public upon paper acceptance (reviewers have access to the secret
  preview link).
- All other csv and Rds files needed to run the pipeline are available
  in `data/` apart from `REMIT_data.parquet`
- The 160mb covariate stack `REMIT_data.parquet` file can also be found
  in the Zenodo archive.

#### Repository Content

- This repository holds the targets-based pipeline for predicting the
  epidemiological dynamics of RVFV across Africa. It consists primarily
  of training a Quantile Random Forest, but also contains steps to fit
  GAMs to produce smooth CDFs and various forms of model assessment and
  visualization of predictions.
- For a walkthrough on the coding pipeline see
  docs/REMIT_Code_Walkthrough.docx
- For metadata on all of the data files used in this project see
  docs/metadata.xlsx
- Note: the main covariate stack for this project comes from openRVFcast
  (<https://github.com/One-Health-Research-Consulting/open-rvfcast>)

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
