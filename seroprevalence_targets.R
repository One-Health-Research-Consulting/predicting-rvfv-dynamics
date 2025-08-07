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

## use either "simulated" or "empirical" data
data_type <- "simulated"
source("_targets_settings.R")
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
  ## NOTE: To fully link the simulated and empirical pipelines, need to add into this function the
   ## generation of the grid of Africa
  tar_target(cleaned_data        , clean_data(imported_data))
  ## NOTE: prepare_covariates function from last commit deprecated due to cleanup in openrvfcast
   ## that resolved many of the issues that function resolved here. See previous commit for more info
  ## NOTE: For a readme on the potential covariates see "data/REMIT_data_readme.csv"
, tar_target(prepared_covariates , prepare_covariates(
    source_names = c("data/REMIT_data.parquet")
  , africa_rast  = "data/Africa_raster_template.Rds"
  ))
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
  
  ## Two alternative ways to simulate data. First a non-dynamic function for early
  ## dev that uses three covariates and a simulated x-y grid. Below is a function
  ## to simulate using covariates from openrvfcast and an arbitrary number of covariates
  ## NOTE: change the target to "example_data" for the desired function and the other
  ## to some other name
  ## NOTE: Could probably do this more cleanly using .env, but this is fine for now
  tar_target(example_data_old, simulate_example_data(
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
    , cov_range       = c(-3, 3)
    ## Can use a simulation or true covariates
    , xy_coords_file  = "data/simulated_xygrid.Rds"
  ))
  
, tar_target(example_data, simulate_example_data_alt(
      n_total         = 1200
    , n_per           = 100
    , rift_prev       = 0.8
    , eff_size_range  = c(-3, 3)
    , prop_in_epi     = 0.3
    , beta_dist_coefs = data.frame(
      regime = c("little rvf", "EIP", "epidemic", "endemic")
      , beta1  = c(0.01, 1.5, 12, 15)  
      , beta2  = c(10  , 10 , 6 , 22.5) 
    )
    , extra_effect_epi = c(-1, 1)
    , target_quantile  = target_quantiles
    , has_rift_bump    = 2
    ## Can use a simulation or true covariates
    , xy_coords_file   = prepared_covariates
  ))
  
, tar_target(final_data, {
   if (data_type == "simulated") {
     example_data %>% rename(data_for_fitting = simulated_data)
   } else if (data_type == "empirical") {
     cleaned_data %>% filter(dataset == "sero_data") %>% dplyr::select(cleaned_data) %>%
       rename(cleaned_data = data_for_fitting)
   } else {
     break("Data choice must be one of simulated or empirical")
   }
})
  
)

## Analysis
analysis_targets <- tar_plan(
  tar_target(qr_fit, fit_parametric_qr(
    dat             = final_data
  , target_quantile = target_quantiles[c(5, 8)]
  , make_plot       = FALSE
))
## CONSIDERATION: Some form of spatial blocking for choosing holdout data
, tar_target(splitted_data, split_data(
    dat                = final_data
  , holdout_proportion = 0.2
))
, tar_target(final_data_updated, update_data(
    dat           = final_data
  , splitted_data = splitted_data
))

## CONSIDERATION: Some form of spatial blocking for choosing CV folds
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
    tuning.t    = prepped_workflow_rf[1, ]
  , grid.t      = prepped_grid_rf[1, ]
  , folds.t     = prepped_folds[1, ]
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
, tar_target(fitted_model_rf, {
  fit <- fit_model_rf(
    best_set.t = selected_best_rf
  , train_data = splitted_data$train_data[[1]]
  )
  bind_cols(selected_best_rf, fit)
  }, pattern = map(selected_best_rf))

, tar_target(fitted_model_gbm, {
  fit <- fit_model_gbm(
    best_set.t = selected_best_gbm
  , train_data = splitted_data$train_data[[1]]
  )
  bind_cols(selected_best_gbm, fit)
  }, pattern = map(selected_best_gbm))

, tar_target(fitted_models, {bind_rows(fitted_model_rf, fitted_model_gbm)})

## NOTE: need to clean up function to allow for factors. Issue at step_normalize()
, tar_target(aoa_envelope, {
   apply(modeling_methods %>% matrix(), 1, FUN = function(x) {
     compute_aoa(
       model_fit           = (fitted_models %>% filter(Method == x, quantile == 0.5) %>% pull(fitted_model))[[1]] 
     , training_data       = splitted_data$train_data[[1]]
     , prediction_data.all = final_data_updated$xy_coords[[1]]
     , method              = x
     )
   }) %>% do.call("rbind", .)
})

## Make predictions for the full dataset, but make note if they are test or not
, tar_target(model_preds_test, build_predictions_wrapper(
    fitted_model = fitted_models
  , predict_data = final_data_updated$data_for_prediction[[1]]
), pattern = map(fitted_models))

## Break up for dynamic branching
, tar_target(prepared_predictions_test, prepare_predictions(preds = model_preds_test))

)

## Use the predictions from the fits to assess fit and look for clustering for
 ## addressing the hypothesis about transmission regimes
diagnosis_targets <- tar_plan(
  
  ## NOTE: Need to rebuild the target for the prediction correlation matrix
   ## given the new structure for prepared_predictions_test
 tar_target(built_cdf_pdf, build_cdf_pdf(
   preds   = prepared_predictions_test
), pattern = map(prepared_predictions_test))

## NOTE: need to update so that this makes the appropriate comparisons given the change in
 ## structure
, tar_target(crps_outcomes, generate_crps_metric(
   dat   = splitted_data$test_data[[1]] %>% mutate(holdout_id = seq(n()))
 , preds = built_cdf_pdf
))

## Estimates for just test data
, tar_target(distributional_summaries_test, calculate_distributional_summaries(
   dat         = final_data_updated$data_for_prediction[[1]] %>% filter(data_type == "test")
 , preds       = built_cdf_pdf
 , methods     = modeling_methods
 , known_cats  = TRUE
 , num_out     = 5
))

## Estimates for all data for use in making predictions for out of sample map pixels
, tar_target(distributional_summaries_all, calculate_distributional_summaries(
   dat         = final_data_updated$data_for_prediction[[1]]
 , preds       = built_cdf_pdf
 , methods     = modeling_methods
 , known_cats  = TRUE
 , num_out     = 5
))

## For the function below, dynamic branching can be done only over a defined target
 ## so pull out the chunked xy coords and define that as a target here
, tar_target(xy_chunked
             , final_data_updated$xy_coords[[1]] %>% 
               mutate(index = seq(n())) %>%
               mutate(chunk_up = floor(index / 200) + 1) %>% 
               split_tibble(., "chunk_up") %>% tibble() %>% 
               rename(chunk = 1)
             )

## Make predictions for entire map, but do so a chunk at a time and only save the 
## summarized output for memory considerations
, tar_target(prepared_predictions_map, out_of_data_est_wrapper(
    preds        = fitted_models
  , predict_data = xy_chunked
  , wmat_stuff   = distributional_summaries_all %>% 
    dplyr::select(Method, cdfmat, wmat, clusts, proto, seps)
), pattern = map(xy_chunked))

## Alternative strategy for making predictions for the entire map. 
 ## NOTE: Can toggle between these by simply changing if predictions_map
 ## below relies upon prepared_predictions_map or _alt
, tar_target(prepared_predictions_map_alt, out_of_data_est_wrapper_alt(
    preds        = fitted_models
  , predict_data = xy_chunked
  , wmat_stuff   = distributional_summaries_all %>% 
      dplyr::select(Method, cdfmat, wmat, clusts, proto, seps)
), pattern = map(xy_chunked))

## Quick aside to compare these two options
#, tar_target( , )

## adding coordinates for plotting
, tar_target(predictions_map, {
    prepared_predictions_map %>% 
    left_join(., final_data_updated$xy_coords[[1]]) %>%
    filter(type == "prototype") %>%
    group_by(Method) %>%
    mutate(sing_dist = sing_dist/max(sing_dist))
})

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
   preds           = model_preds_test
 , target_cov      = "x1"
 , target_quantile = target_quantiles[c(5, 8)]
))
, tar_target(plotted_map, plot_map(
   preds = predictions_map %>% 
     ## NOTE: clusters NUMBERS can differ by method, need to look at shape
       ## For example, when fitting with example data gmb cluster 1 == rf cluster 3
     mutate(
        cluster = ifelse(Method == "gbm" & cluster == 1, 4, cluster)
      , cluster = ifelse(Method == "gbm" & cluster == 3, 1, cluster)
      , cluster = ifelse(Method == "gbm" & cluster == 4, 3, cluster)
       )
 , aoa   = aoa_envelope
 , dat   = final_data_updated$data_for_prediction[[1]] %>% filter(data_type == "training")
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
, tar_target(fitted_model_plots_to_save, {
    tibble(
      filename = c(
       "cluster_plot", "confusion_plot", "cov_clust_plot"
     , "quantile_cor_plot", "map_prediction"
      )
    , ggplot   = list(
      gridExtra::grid.arrange(distributional_summaries_test$cluster_plot[[1]]
                              , distributional_summaries_test$cluster_plot[[2]], ncol = 2)
     , gridExtra::grid.arrange(distributional_summaries_test$confusion_plot[[1]]
                              , distributional_summaries_test$confusion_plot[[2]], ncol = 2)
     , gridExtra::grid.arrange(distributional_summaries_test$cov_clust_plot[[1]]
                               , distributional_summaries_test$cov_clust_plot[[2]], ncol = 2)
     , plotted_cor
     , plotted_map
    )
    )
})
, tar_target(write_data_figures, {
  ggsave(
      filename = "outputs/data_plots.pdf" 
    , plot     = marrangeGrob(, nrow = 1, ncol = 1) 
    , width    = 15
    , height   = 9
  )
})
, tar_target(write_model_figures, {
   for (i in 1:nrow(fitted_model_plots_to_save)) {
     ggsave(
         filename = paste("outputs/", fitted_model_plots_to_save[i, ]$filename, ".pdf", sep = "")
       , plot     = marrangeGrob(fitted_model_plots_to_save[i, ]$ggplot, nrow = 1, ncol = 1) 
       , width    = 15
       , height   = 8
     )
   }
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
