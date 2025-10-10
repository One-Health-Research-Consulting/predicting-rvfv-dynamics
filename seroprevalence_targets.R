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

## For simulation data and model dev see commit prior to October 7, code has 
 ## diverged from that simulated data structure.
  ## *Should have a simulation branch -- TO DO

#### Setup  -----------------------------------------------------------------------

suppressPackageStartupMessages(source("packages.R"))
for (f in list.files(here::here("R"), full.names = TRUE)) source (f)
source("_targets_settings.R")
set.seed(10001)

#### Groups of targets ------------------------------------------------------------

#### Data input -------------------------------------------------------------------
data_input_targets <- tar_plan(

  ## Needed data sources
  tar_target(data_sources, c(
    "africa_country_codes"
  , "correcting_ADM1_names_sero"
  , "correcting_ADM1_names_cases"
  , "Africa_administrative_boundaries_wa"
  , "Africa_country_boundaries_wa"
  , "seroprevalence_data"
  , "case_data_bron"
  , "rvf_outbreaks_wahis"
  ))
  
  ## Import the data
, tar_target(imported_data, import_data(data_sources))
 
)

#### A bunch of parameters --------------------------------------------------------
parameter_targets <- tar_plan(
  
  ## radius from each level of precision of lat long seroprevalence data
  tar_target(spatial_distance, data.frame(
    Country_Location   = NA 
  , Region_Location    = 150
  , SubRegion_Location = 50
  , Precise_Location   = 10
  ))
  
  ## Squeeze prior (Jeffrey's being 0.5, 1 -- but we probably want something a bit lighter)
, tar_target(squeezing_prior, c(0.25, 0.5))
  
  ## Model types and tuning parameters
, tar_target(modeling_methods, c("rf", "gbm"))
, tar_target(target_quantiles, seq(0.1, 0.9, by = 0.1))
, tar_target(rf_tune_pars, data.frame(
    ## Number of trees for the Random Forest fit
    ## More trees = [theoretically] better fit, longer runtime
    tree_min         = 1000  
  , tree_max         = 3000
  ## Number of random variables to use to split the tree
  ## features to sample at each split -- Higher = more flexible
  , mtry_min         = 4    
  , mtry_max         = 18
  ## Min number of obs per leaf -- Higher = more smoothing
  , minn_min         = 10   ## Minimum number of points in a node for the node to split
  , minn_max         = 150
  ## sample proportion (see ?sample_prop) maybe roughly between 0.5 and 0.9
  , samp_min         = 0.5
  , samp_max         = 0.9
  ## Actual number of hyperparameter sets
  , size             = 150
  ))
, tar_target(gbm_tune_pars, data.frame(
    tree_min       = 1000
  , tree_max       = 3500
  ## Max depth of individual trees -- Deeper = more complex interactions
  , tree_dep_min   = 3
  , tree_dep_max   = 10
  ## Step size for boosting updates -- Small = slow learning, stable
  ## max learn rate maybe somewhere around 0.1
  , learn_rate_min = 0.01
  , learn_rate_max = 0.08
  ## min_n maybe around 50
  , minn_min       = 50
  , minn_max       = 200
  ## Min gain required to make split -- Controls tree growth
  ## loss reduction maybe somewhere between 0.5 and 5
  , loss_red_min   = 0.5
  , loss_red_max   = 5
  ## mtry roughly 1/3 of n_predictors to n_predictors
  , mtry_min       = 6
  , mtry_max       = 18
  ## sample proportion (see ?sample_prop) maybe roughly between 0.5 and 0.9
  , samp_min       = 0.5
  , samp_max       = 0.9
  ## Actual number of hyperparameter sets
  , size           = 150
  ))

)

#### Data processing --------------------------------------------------------------
data_processing_targets <- tar_plan(
  
  ## Intermediate step of joined / cleaned seroprevalence and case data
  tar_target(partially_cleaned_data, clean_data(
    raw_data      = imported_data
  , squeeze_prior = squeezing_prior
  ))
  
  ## Covariate data pulled from openrvfcast
, tar_target(prepared_covariates, prepare_covariates(
    source_names = c("data/REMIT_data.parquet")
  , africa_rast  = "data/Africa_raster_template.Rds"
  ))

  ## Summarize covariate data spatially for the scale of all seroprevalence data
, tar_target(finalized_data, finalize_data(
    all_dat          = partially_cleaned_data
  , spat_dat         = prepared_covariates
  , spatial_distance = spatial_distance
  , covs_to_keep     = "data/covs_to_keep_debug.csv"
  ))

## Extract data for model fitting
, tar_target(model_data, 
    finalized_data %>% 
    filter(dataset == "seroprevalence_data") %>% 
    dplyr::select(cleaned_data) %>%
    dplyr::rename(data_for_fitting = cleaned_data)
  )

)

#### Preparation for Analysis -----------------------------------------------------
analysis_prep_targets <- tar_plan(
  
  ## Split data considering space
  tar_target(splitted_data, split_data_spatially(
    data = model_data$data_for_fitting[[1]]
  , outer_cell_size_km = 2000
  , target_prop   = 0.20
  , buffer_km     = 50
  , balance_vars  = c("Species", "Outbreak_Numeric")
  , balance_tol   = 0.10
  , x_val         = "Longitude"
  , y_val         = "Latitude"
  , seed          = 10001
  ))
  
  ## Join data for fitting and testing for downstream pipeline steps
, tar_target(model_data_updated, 
             rbind(
               splitted_data$outer_train %>% mutate(data_type = "training", .before = 1)
             , splitted_data$outer_train %>% mutate(data_type = "test", .before = 1)
             ) %>% relocate(lon, lat, .after = data_type)
            )

  ## Fold training data
, tar_target(folded_data, fold_data_spatially(
    outer_train  = splitted_data$outer_train
  , n_folds      = 20
  , min_block_n  = 20
  , buffer_km    = 50
  , seed         = 10002
  , cell_km_min  = 1000
  , cell_km_max  = 2000
  , max_iter     = 10   
  ))

  ## Create model "recipe"
, tar_target(model_recipe,
              recipe(y ~ ., data = splitted_data$outer_train) %>%
               update_role(block_id, new_role = "id") %>%
               update_role(lon, new_role = "id") %>%
               update_role(lat, new_role = "id")
             )

  ## Prep work to build the structures needed for parameter tuning
, tar_target(prepared_tuning, prepare_for_tuning(
    this_quantile = target_quantiles
  , rf_tune_pars  = rf_tune_pars
  , gbm_tune_pars = gbm_tune_pars
  , model_def     = model_recipe
  ), pattern = map(target_quantiles)
  )

## Prep for model tuning. Need to jump through some hoops here because all of the pipeline
 ## previously was written to simply call tune::tune_grid. However, this does not work for
 ## a custom metric inside of targets with dynamic branching. So the alternative strategy
 ## used here is to pull out the needed pieces and pass these to a custom function that
 ## pulls out the important guts of tune_grid -- fitting the model to each quantile with
 ## the appropriate pinball loss for all hyperparaters across all CV folds.
, tar_target(prepped_folds       , folded_data$rset)
, tar_target(prepped_workflow_rf , (prepared_tuning %>% filter(Method == "rf")))
, tar_target(prepped_workflow_gbm, (prepared_tuning %>% filter(Method == "gbm")))

)

#### Actual Analysis --------------------------------------------------------------
analysis_targets <- tar_plan(

####
## All steps in order for RF followed by GBM
####
  
## First stage of tuning: coarse grid RF
  tar_target(tuned_model_rf, 
    custom_alt_tune_grid(
      tuning.t    = prepped_workflow_rf
    , folds.t     = prepped_folds
    )
    , pattern = cross(prepped_workflow_rf, prepped_folds)
    , error   = "null"
  )

## Second stage of tuning: fine grid for RF around the best set found in the coarse grid search
 ## Extract the single best for each quantile and redo the search over the same folds for all of
  ## the quantiles for this finer grid
, tar_target(second_grid_rf, build_fine_grid(
  coarse_tune = tuned_model_rf
  , grid_size   = 100
  , model       = "rf"
))

, tar_target(prepped_workflow_rf_fine, {
  new_grid <- tibble(
    quantile = unique(second_grid_rf$quantile)
    ,  tune_grid = (second_grid_rf %>% split_tibble(., "quantile"))
  )
  prepared_tuning %>% filter(Method == "rf") %>% 
    dplyr::select(-tune_grid) %>%
    left_join(., new_grid)
})

, tar_target(tuned_model_rf_fine, 
             custom_alt_tune_grid(
               tuning.t    = prepped_workflow_rf_fine
             , folds.t     = prepped_folds
             )
             , pattern = cross(prepped_workflow_rf_fine, prepped_folds)
             , error   = "null"
)

## Now that we have tuned our model we can bring all of this back together and
 ## identify the best set of hyperparameters for each method. Once done, we can
 ## then send this set of parameters in to the function following to update the 
 ## workflow with that set of hyperparamters to use to fit the entire training
 ## set with no withheld data
, tar_target(selected_best_rf , prepped_workflow_rf_fine %>% left_join(. , select_best(tuned_model_rf_fine)))

## Fit with the best. Need the best parameter sets and the prepared workflows for each quantile
, tar_target(fitted_model_rf, {
  fit <- fit_model_rf(
    best_set.t = selected_best_rf
    , train_data = splitted_data$outer_train
  )
  bind_cols(selected_best_rf, fit)
}, pattern = map(selected_best_rf))

## GBM

, tar_target(tuned_model_gbm, 
    custom_alt_tune_grid(
      tuning.t    = prepped_workflow_gbm
    , folds.t     = prepped_folds
    )
    , pattern = cross(prepped_workflow_gbm, prepped_folds)
    , error   = "null"
  ) 

, tar_target(second_grid_gbm, build_fine_grid(
    coarse_tune = tuned_model_gbm
  , grid_size   = 100
  , model       = "gbm"
  ))

, tar_target(prepped_workflow_gbm_fine, {
    new_grid <- tibble(
       quantile = unique(second_grid_gbm$quantile)
    ,  tune_grid = (second_grid_gbm %>% split_tibble(., "quantile"))
      )
    prepared_tuning %>% filter(Method == "gbm") %>% 
      dplyr::select(-tune_grid) %>%
      left_join(., new_grid)
  })

, tar_target(tuned_model_gbm_fine, 
    custom_alt_tune_grid(
      tuning.t    = prepped_workflow_gbm_fine
    , folds.t     = prepped_folds
    )
    , pattern = cross(prepped_workflow_gbm_fine, prepped_folds)
    , error   = "null"
  )

, tar_target(selected_best_gbm, prepped_workflow_gbm_fine %>% left_join(., select_best(tuned_model_gbm_fine)))

, tar_target(fitted_model_gbm, {
  fit <- fit_model_gbm(
    best_set.t = selected_best_gbm
  , train_data = splitted_data$outer_train
  )
  bind_cols(selected_best_gbm, fit)
  }, pattern = map(selected_best_gbm))

####
## Now that both are fit, join
####

, tar_target(fitted_models, {bind_rows(fitted_model_rf, fitted_model_gbm)})


####
## Calculate area of applicability
####

, tar_target(aoa_envelope, {
   apply(modeling_methods %>% matrix(), 1, FUN = function(x) {
     compute_aoa(
       model_fit           = (fitted_models %>% filter(Method == x, quantile == 0.5) %>% pull(fitted_model))[[1]] 
     , training_data       = splitted_data$outer_train
     , prediction_data.all = model_data_updated
     , method              = x
     )
   }) %>% do.call("rbind", .)
})

## Make predictions for the full dataset, but make note if they are test or not
, tar_target(model_preds_test, build_predictions_wrapper(
    fitted_model = fitted_models
  , predict_data = model_data_updated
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
   dat         = model_data_updated$data_for_prediction[[1]] %>% filter(data_type == "test")
 , preds       = built_cdf_pdf
 , methods     = modeling_methods
 , known_cats  = TRUE
 , num_out     = 5
))

## Estimates for all data for use in making predictions for out of sample map pixels
, tar_target(distributional_summaries_all, calculate_distributional_summaries(
   dat         = model_data_updated$data_for_prediction[[1]]
 , preds       = built_cdf_pdf
 , methods     = modeling_methods
 , known_cats  = TRUE
 , num_out     = 5
))

## For the function below, dynamic branching can be done only over a defined target
 ## so pull out the chunked xy coords and define that as a target here
, tar_target(xy_chunked
             , model_data_updated$xy_coords[[1]] %>% 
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

## adding coordinates for plotting
, tar_target(predictions_map, {
    prepared_predictions_map %>% 
    left_join(., model_data_updated$xy_coords[[1]]) %>%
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
 , dat   = model_data_updated$data_for_prediction[[1]] %>% filter(data_type == "training")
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
, parameter_targets
, data_processing_targets
, analysis_prep_targets
, analysis_targets
, diagnosis_targets
, plotting_targets
, write_targets
)
