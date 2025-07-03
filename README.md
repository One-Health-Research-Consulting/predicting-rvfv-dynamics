
<!-- README.Rmd generates README.pdf. Edit here to change that file -->

#### Project Description

- Repo for RVFV spatial analysis, ecological niche analysis, modeling
  seroprevalence in order to estimate/classify transmission regimes of
  Rift Valley Fever, and the integration of these modeling streams

#### Most recent progress (as of EoD July 3)

- Finally overcame lots of issues with the combo of targets dynamic
  branching with yardstick and tune given the custom loss function. Full
  pipeline now in targets up through getting the prediction matrix on
  the holdout data.
- Lots of technical debt built up and currently have a very messy
  targets file, so not pushed yet. Will start with cleaning that up then
  push work to repo on Monday or Tuesday

#### Next steps (as of EoD July 3)

- 0)  Clean up and push current progress on the targets workflow to
      github
- 1)  Write and incorporate the following functions into targets to
      finish out the pipeline: CDF building, CRPS calculation, summary
      of CDFs for disentangling transmission regimes, plotting
- 2)  Test the full pipeline with a variety of simulated data – more
      messy more covariates etc.
- 3)  Move to pulling together all of the covariates for model fitting
      for the real data. Figure out spatially blocking Africa, etc. etc.
- (**Bonus**) Get to the bottom of the exact difference between the
  methods of quantile prediction between RF and GBM; Move progress notes
  and ToDos to github issues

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
