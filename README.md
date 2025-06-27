
<!-- README.Rmd generates README.pdf. Edit here to change that file -->

#### Project Description

- Repo for RVFV spatial analysis, ecological niche analysis, modeling
  seroprevalence in order to estimate/classify transmission regimes of
  Rift Valley Fever, and the integration of these modeling streams

#### Most recent progress (as of EoD June 27)

- Happy with conceptual understanding and tuning of GBM. Near working
  example of full pipeline **currently outside of targets**. Expect to
  need a day or two to finish up full pipeline function then can break
  into small targets

#### Next steps (as of EoD June 27)

- 1)  Finish full single function based pipeline. Make figure of example
      fit on simulated data
- 2)  Move full pipeline to targets
- 3)  Explore model performance using full pipeline in targets on
      various simulated datasets. Compare the impact of a few different
      tuning decisions across datasets.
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
