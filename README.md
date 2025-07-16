
<!-- README.Rmd generates README.pdf. Edit here to change that file -->

#### Project Description

- Repo for RVFV spatial analysis, ecological niche analysis, modeling
  seroprevalence in order to estimate/classify transmission regimes of
  Rift Valley Fever, and the integration of these modeling streams

#### Most recent progress (as of July 16)

- Some decent progress on covaraites (many bugs remain). Some progress
  on updating simulation using covariates from across Africa. Nothing
  fully working yet, but wanted to push before being away for a few
  days.

#### Next steps (as of July 16)

- 1)  Pull covaraites from openrvfcast for model fitting for the real
      data. Try large numbers of *spatial* covaraites in the simulation.
      *In progress as of July 16*
- 2)  Figure out the scale of spatial blocking of Africa for serology
      work (relative to the spatial scale used to build the covraties
      for openrvfcast)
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
