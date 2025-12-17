
<!-- README.Rmd generates README.pdf. Edit here to change that file -->

#### Project Description

- Repo for RVFV spatial analysis, ecological niche analysis, modeling
  seroprevalence in order to estimate/classify transmission regimes of
  Rift Valley Fever, and the integration of these modeling streams

#### Most recent progress (as of Wed December 17th)

- Model fit
- First validation figures with cases
- Crosstalk interactive plots

#### Next steps (as of Wed December 17th)

- 1)  Figure out how to deal with and present uncertainty
- 2)  Finish extracting human seroprevalence and FOI data
- 3)  Figure out how to validate with human seroprevalence, FOI, and
      age-stratified data
- 4)  Determine best visualizations
- 5)  Writing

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
    “project” within the .env file. NOTE that remaining as of December
    17, there is only one option.
