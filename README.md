
<!-- README.Rmd generates README.pdf. Edit here to change that file -->

#### Project Description

- Repo for RVFV spatial analysis, ecological niche analysis, modeling
  seroprevalence in order to estimate/classify transmission regimes of
  Rift Valley Fever, and the integration of these modeling streams

#### Most recent progress (as of July 24)

- Pipeline working through to making predictions for the whole of Africa
  (still using simulated data). Got some issues with crew and targets
  that causes some dynamic branching failures that I am yet to resolve.

#### Next steps (as of July 24)

- 1)  Resolve crew and targets issues with dynamic branching for large
      target
- 2)  Fix problems with covariates
- 3)  Simulate with some “realistic” effect sizes and make some slides
      for TAZ trip

#### Repository Structure and Reproducibility

- `data/` data (empirical and/or saved simulated)
- `R/` functions used in this analysis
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
