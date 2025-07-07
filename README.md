
<!-- README.Rmd generates README.pdf. Edit here to change that file -->

#### Project Description

- Repo for RVFV spatial analysis, ecological niche analysis, modeling
  seroprevalence in order to estimate/classify transmission regimes of
  Rift Valley Fever, and the integration of these modeling streams

#### Most recent progress (as of EoD July 7)

- Solid progress on pipeline phases downstream of fitting and collating
  the predictions from all fits on all quantiles
- Checked code, commented on git issues, planned next ToDo steps

#### Next steps (as of EoD July 7)

- 1)  Test the full pipeline with a variety of simulated data – more
      messy more covariates etc.
- 2)  Work on pulling together all of the covariates for model fitting
      for the real data. Figure out spatially blocking Africa, etc. etc.
- 3)  Build code for area of applicability analysis and run for some
      initial figures for the kickoff meeting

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
