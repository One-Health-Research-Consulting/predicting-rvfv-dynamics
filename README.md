
<!-- README.Rmd generates README.pdf. Edit here to change that file -->

#### Project Description

- Repo for RVFV spatial analysis, ecological niche analysis, modeling
  seroprevalence in order to estimate/classify transmission regimes of
  Rift Valley Fever, and the integration of these modeling streams

#### Most recent progress (as of July 25)

- Pipeline working through to making predictions for the whole of Africa
  (still using simulated data). Targets seems to be working with long
  seconds_XXXX parameters in crew::crew_controller_local but slower
- A reasonable example pulled together for proof-of-concept for TAZ
  visit
- Time to step away from REMIT for now – though there are always more
  improvements to make to the pipeline, most of this can wait until the
  empirical data is gathered.

#### Next steps (as of July 25)

- 1)  Possibly continue to work on crew and targets issues with dynamic
      branching for large target, but ok for now
- 2)  Fix problems with covariates (in openrvfcast)
- 3)  Choose covariates for model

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
