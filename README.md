
<!-- README.Rmd generates README.pdf. Edit here to change that file -->

#### Project Description

- Repo for RVFV spatial analysis, ecological niche analysis, modeling
  seroprevalence in order to estimate/classify transmission regimes of
  Rift Valley Fever, and the integration of these modeling streams

#### Most recent progress (as of EoD June 26)

- After quite a bit of exploration of tuning and fixing some bugs with
  the pinball loss function, RF and GBM are producing similar*ish*
  results for clean data

#### Next steps (as of EoD June 26)

- Continue to play with tuning for the GBM
- Figure out how to get building the pinball loss dynamic with the
  quantile argument. Currently I have only made it work by hard coding
  and re-sourcing a script that builds new functions. However, this
  isn’t working with tar_make()
- Get to the bottom of the exact difference between the methods of
  quantile prediction between RF and GBM
- Work with much messier data
- Try more predictors
- Move progress notes and ToDos to github issues

#### Repository Structure and Reproducibility

- `data/` data (empirical and/or saved simulated)
- `R/` functions used in this analysis
- `R_source/` scripts of R code *not entirely composed of functions*
  that is clustered and sourced
- `models/` any model definitions if they get saved separately (e.g., a
  stan model)
- `reports/` code for R Markdown reports
- `outputs/` contains output data files and figures
- This project uses the `targets` package to create its analysis
  pipeline. The steps are defined in the `_targets.R` file and the
  workflow can be executed by running `targets::tar_make()`.
  - Note: For this repository which will have a few parallel work
    projects, multiple targets pipelines will each use a different
    targets file. You can move between them by selecting a different
    “project” within the .env file. NOTE that as of June 19, there is
    only one option.
