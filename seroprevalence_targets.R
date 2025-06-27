################################################################################
### Project build script                                                     ###
################################################################################

# Load packages (in packages.R) and load project-specific functions in R folder
suppressPackageStartupMessages(source("packages.R"))
for (f in list.files(here::here("R"), full.names = TRUE)) source (f)

# Setup  -----------------------------------------------------------------------
set.seed(123)

# Groups of targets ------------------------------------------------------------

## Data input
data_input_targets <- tar_plan(
  tar_target(imported_data, import_data(c(
    "africa_country_codes"
  , "correcting_ADM1_names_sero"
  , "correcting_ADM1_names_cases"
  , "Africa_administrative_boundaries_wa"
  , "Africa_country_boundaries_wa"
  , "sero_data_bron"
  , "sero_data_clark"
  , "clark_sources_needed"
  , "bron_sources"
  , "case_data_bron"
  , "rvf_outbreaks_wahis"
  ))
 )
)

## Data processing
data_processing_targets <- tar_plan(
  tar_target(cleaned_data        , clean_data(imported_data))
, tar_target(data_need_priorities, determine_data_needs(cleaned_data))
)

## Analysis
analysis_targets <- tar_plan(
  tar_target(target_quantiles, c(0.5, 0.8))
, tar_target(example_data, simulate_example_data(
    n_total         = 1200
  , n_per           = 100
  , rift_prev       = 0.8
  , eff_size        = c(3, 1, -1)
  , prop_in_epi     = 0.3
  , beta_dist_coefs = data.frame(
      regime = c("little rvf", "EIP", "epidemic", "endemic")
#   , beta1  = c(0.1, 1 , 20, 60)
#   , beta2  = c(1  , 10, 10, 90)
    , beta1  = c(0.1, 1.5, 12, 15)
    , beta2  = c(1  , 10 , 10, 22.5)
  )
  , extra_effect_x1 = 0.5
  , target_quantile = target_quantiles
  ))
  ## Note: Much of this pipeline learned from
   ## https://mdneuzerling.com/post/machine-learning-pipelines-with-tidymodels-and-targets/
  ## NOTE: Currently non-dynamic and will only work with target_quantiles of length 2
   ## (meant to be median and w/e choice for the upper quantile)
, tar_target(methods_test, test_methods(
    sim_data           = example_data
  , target_quantile    = target_quantiles
  , holdout_proportion = 0.2
  , num_best           = 1
  , rf_tune_pars       = data.frame(
      ## Number of trees for the Random Forest fit
      tree_min         = 500
    , tree_max         = 2000
      ## Number of random variables to use to split the tree
    , mtry_min         = 1
    , mtry_max         = 3
      ## Minimum number of points in a node for the node to split
    , minn_min         = 10
    , minn_max         = 100
      ## Number of cross validation folds
    , n_cv_folds       = 5
      ## Number of grid levels for RF -- expand for real fitting, 3 fine for debugging
    , n_fr_grid_levels = 3
   )
  , gbm_tune_pars   = data.frame(
      tree_min       = 100
    , tree_max       = 1500
    , tree_dep_min   = 4
    , tree_dep_max   = 10
    , learn_rate_min = 0.01
    , learn_rate_max = 0.5
    , minn_min       = 5
    , minn_max       = 100
    , loss_red_min   = 0
    , loss_red_max   = 0.5
    , mtry_min       = 1
    , mtry_max       = 3
    , size           = 20
   )
  ))
)

## Summarize Analysis
# cleanup_targets <- tar_plan()

## Plot Output
plotting_targets <- tar_plan(
  tar_target(plotted_data, plot_data(cleaned_data))
)

## Save Outputs
write_targets <- tar_plan(
  tar_target(write_data_need_priorities, write.csv(
    data_need_priorities
  , "outputs/data_need_priorities.csv"
  ))
, tar_target(write_plotted_data, {
    ggsave(
      filename = "outputs/data_plots.pdf" 
    , plot     = marrangeGrob(plotted_data$plot, nrow = 1, ncol = 1) 
    , width    = 15
    , height   = 9
    )
  })
)

## Report
#report_targets <- tar_plan()

# List targets -----------------------------------------------------------------

list(
  data_input_targets
, data_processing_targets
, analysis_targets
#, cleanup_targets
, plotting_targets
#, report_targets
, write_targets
)
