################################################################################
### Project build script                                                     ###
################################################################################

# Notes ------------------------------------------------------------------------
## Due to a number of issues with tune::tune_grid() and the custom pinball metric,
 ## targets, and dynamic branching, the current workflow is a bit confusingly built.
 ## That being said, it may actually make sense to keep the downstream (computationally
 ## heavy) work of tuning, fitting, and predicting for RF and GBM separate, because
 ## after more work it may make more sense to only continue with one strategy or the
 ## other.

# Load packages (in packages.R) and load project-specific functions in R folder
suppressPackageStartupMessages(source("packages.R"))
for (f in list.files(here::here("R"), full.names = TRUE)) source (f)

# Setup  -----------------------------------------------------------------------
## Setup for future package for parallelization. This is the max allowable number of workers
nworker <- 5
nthread <- 5
future::plan(future.callr::callr, workers = nworker)

set.seed(10001)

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

## A bunch of parameters
setup_targets <- tar_plan(
  tar_target(modeling_methods, c("rf", "gbm"))
, tar_target(target_quantiles, seq(0.1, 0.9, by = 0.1))
, tar_target(rf_tune_pars, data.frame(
    tree_min         = 500  ## Number of trees for the Random Forest fit
  , tree_max         = 2000
  , mtry_min         = 1    ## Number of random variables to use to split the tree
  , mtry_max         = 3
  , minn_min         = 10   ## Minimum number of points in a node for the node to split
  , minn_max         = 100
  , n_fr_grid_levels = 3    ## Number of grid levels for RF
  ))
, tar_target(gbm_tune_pars, data.frame(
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
  , size           = 20))
)

## Data simulation
simulation_targets <- tar_plan(
  tar_target(example_data, simulate_example_data(
      n_total         = 1200
    , n_per           = 100
    , rift_prev       = 0.8
    , eff_size        = c(3, 2, -1)
    , prop_in_epi     = 0.3
    , beta_dist_coefs = data.frame(
        regime = c("little rvf", "EIP", "epidemic", "endemic")
      , beta1  = c(0.1, 1.5, 12, 15)   # beta1  = c(0.1, 1 , 20, 60)
      , beta2  = c(1  , 10 , 6 , 22.5) # beta2  = c(1  , 10, 10, 90)
    )
    , extra_effect_x1 = 0.5
    , target_quantile = target_quantiles
  ))
)

## Analysis
analysis_targets <- tar_plan(
  tar_target(qr_fit, fit_parametric_qr(
    dat             = example_data
  , target_quantile = target_quantiles[c(5, 8)]
))
, tar_target(splitted_data, split_data(
    dat                = example_data
  , holdout_proportion = 0.2
))
, tar_target(folded_data, fold_data(
    train_data = splitted_data$train_data[[1]]
  , n_folds    = 5    ## Number of cross validation folds     
))
, tar_target(prepared_tuning, prepare_for_tuning(
    this_quantile = target_quantiles
  , folded_data   = folded_data
  , rf_tune_pars  = rf_tune_pars
  , gbm_tune_pars = gbm_tune_pars
), pattern = map(target_quantiles)
)

## Prep for model tuning. Need to jump through some hoops here because all of the pipeline
 ## previously was written to simply call tune::tune_grid. However, this does not work for
 ## a custom metric inside of targets with dynamic branching. So the alternative strategy
 ## used here is to pull out the needed pieces and pass these to a custom function that
 ## pulls out the important guts of tune_grid -- fitting the model to each quantile with
 ## the appropriate pinball loss for all hyperparaters across all CV folds.
, tar_target(prepped_folds       , folded_data$cv_folds[[1]])
, tar_target(prepped_workflow_rf , (prepared_tuning %>% filter(Method == "rf") %>% dplyr::select(-tune_grid)))
, tar_target(prepped_workflow_gbm, (prepared_tuning %>% filter(Method == "gbm") %>% dplyr::select(-tune_grid)))
, tar_target(prepped_grid_rf     , (prepared_tuning %>% filter(Method == "rf") %>% pull(tune_grid))[[1]])
, tar_target(prepped_grid_gbm    , (prepared_tuning %>% filter(Method == "gbm") %>% pull(tune_grid))[[1]])

, tar_target(tuned_model_rf, 
  custom_alt_tune_grid(
    tuning.t    = prepped_workflow_rf
  , grid.t      = prepped_grid_rf
  , folds.t     = prepped_folds
  )
  , pattern = cross(prepped_workflow_rf, prepped_folds, prepped_grid_rf)
)

, tar_target(tuned_model_gbm, 
  custom_alt_tune_grid(
    tuning.t    = prepped_workflow_gbm
  , grid.t      = prepped_grid_gbm
  , folds.t     = prepped_folds
  )
  , pattern = cross(prepped_workflow_gbm, prepped_folds, prepped_grid_gbm)
)

## Now that we have tuned our model we can bring all of this back together and
 ## identify the best set of hyperparameters for each method. Once done, we can
 ## then send this set of parameters in to the function following to update the 
 ## workflow with that set of hyperparamters to use to fit the entire training
 ## set with no withheld data
, tar_target(selected_best_rf , prepped_workflow_rf %>% left_join(. , select_best_rf(tuned_model_rf)))
, tar_target(selected_best_gbm, prepped_workflow_gbm %>% left_join(., select_best_gbm(tuned_model_gbm)))

## Fit with the best. Need the best parameter sets and the prepared workflows for each quantile
, tar_target(fitted_model_rf, fit_model_rf(
    best_set.t = selected_best_rf
  , train_data = splitted_data$train_data[[1]]
  , test_data  = splitted_data$test_data[[1]]
), pattern = map(selected_best_rf))

, tar_target(fitted_model_gbm, fit_model_gbm(
    best_set.t = selected_best_gbm
  , train_data = splitted_data$train_data[[1]]
  , test_data  = splitted_data$test_data[[1]]
), pattern = map(selected_best_gbm))

, tar_target(fitted_model, {
  if (all(c("rf", "gbm") %in% modeling_methods)) {
    rbind(fitted_model_rf, fitted_model_gbm) %>%
      group_by(Method, Quantile) %>% 
      mutate(holdout_id = seq(n()))
    } else if (modeling_methods == "rf") {
      fitted_model_rf %>% group_by(Method, Quantile) %>% mutate(holdout_id = seq(n()))
    } else {
      fitted_model_gbm %>% group_by(Method, Quantile) %>% mutate(holdout_id = seq(n()))
    }
  })

)

## Use the predictions from the fits to assess fit and look for clustering for
 ## addressing the hypothesis about transmission regimes
diagnosis_targets <- tar_plan(
  tar_target(prediction_matrix, build_prediction_matrix(
    fitted_model = fitted_model
))
, tar_target(built_cdf_pdf, build_cdf_pdf(
   preds   = fitted_model
 , methods = modeling_methods
))
, tar_target(crps_outcomes, generate_crps_metric(
   dat   = splitted_data$test_data[[1]] %>% mutate(holdout_id = seq(n()))
 , preds = built_cdf_pdf
))
, tar_target(distributional_summaries, calculate_distributional_summaries(
   all_dat     = example_data$simulated_data[[1]]
 , holdout_dat = splitted_data$test_data[[1]] %>% mutate(holdout_id = seq(n()))
 , preds       = built_cdf_pdf
 , methods     = modeling_methods
 , known_cats  = TRUE
 , num_out     = 5
))
)

## Plot Output
plotting_targets <- tar_plan(
  tar_target(plotted_data, plot_data(cleaned_data))
, tar_target(plotted_distributional_summaries, plot_distributional_summaries(
   dat             = splitted_data$train_data[[1]]
 , preds           = fitted_model
 , par_fit         = qr_fit$output
 , target_quantile = target_quantiles[c(5, 8)]
))
, tar_target(plotted_cor, plot_cor(
   dat             = example_data$simulated_data[[1]]
 , preds           = prediction_matrix$pred_compare_test_cor[[1]]
 , target_cov      = "x1"
 , target_quantile = target_quantiles[c(5, 8)]
))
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

# List targets -----------------------------------------------------------------

list(
  data_input_targets
, data_processing_targets
, setup_targets
, simulation_targets
, analysis_targets
, diagnosis_targets
, plotting_targets
, write_targets
)
