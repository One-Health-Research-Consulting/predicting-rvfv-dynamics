
<!-- README.Rmd generates README.pdf. Edit here to change that file -->

#### Project Description

- Repo for RVFV spatial analysis, ecological niche analysis, modeling
  seroprevalence in order to estimate/classify transmission regimes of
  Rift Valley Fever, and the integration of these modeling streams

#### Most recent progress (as of Aug 5)

- Updated covariate stack built after continued work on openrvfcast.
  Currently has too many covariates; will need to be reduced for
  modeling; working on ReadMe about choices for discussion in
  Glasgow/TAZ
- Continued progress to be made once data is gathered (minor
  improvements to pipeline and measures of model performance can be made
  in the meantime, though efforts for now are on openrvfcast)

#### Next steps (as of Aug 5)

- 1)  Choose covariates for model
- 2)  Continued work on pipeline
- 3)  Start to test model with real data
- 4)  Possibly continue to work on crew and targets issues with dynamic
      branching for large target, but ok for now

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
