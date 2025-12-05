################################################################################
### Project build script                                                     ###
################################################################################

## Notes ---------------------------------------------------------------------------
## Due to a number of issues with tune::tune_grid() and the custom pinball metric,
 ## targets, and dynamic branching, the current workflow is a bit confusingly built.
 ## That being said, it may actually make sense to keep the downstream (computationally
 ## heavy) work of tuning, fitting, and predicting for RF and GBM separate, because
 ## after more work it may make more sense to only continue with one strategy or the
 ## other.

## To Do --------------------------------------------------------------------------

## 1) For simulation data and model dev see commit prior to October 7, code has 
 ## diverged from that simulated data structure.
  ## *Should have a simulation branch*

## 2) Examine the larger number of cdf clusters over space

#### Setup  -----------------------------------------------------------------------

suppressPackageStartupMessages(source("packages.R"))
for (f in list.files(here::here("R"), full.names = TRUE)) source (f)
source("_targets_settings.R")
set.seed(10001)

## if TRUE, use a small set of covariates for pipeline work
 ## if FALSE, use a large set of covariates for fitting / analysis
fitting_debug <- FALSE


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
  , "Gerken_human_cases"
  , "Gerken_country_epid"))
  
  ## Import the data
, tar_target(imported_data, import_data(data_sources))

  ## And the covariate data pulled from openrvfcast
, tar_target(prepared_covariates, prepare_covariates(
    source_names = c("data/REMIT_data.parquet")
  , africa_rast  = "data/Africa_raster_template.Rds"))

  ## Load the previously created / saved Africa map of sub-regions per Country from openRFVcast
   ## used to: 1) determine regions with cases; 2) summarize sub-country region-level regime predictions;
   ## 3) compare cases at the region level to region-level regime predictions
, tar_target(africa_regions, readRDS("data/africa_regions.Rds"))
 
)

#### A bunch of parameters --------------------------------------------------------
parameter_targets <- tar_plan(
  
  ## radius from each level of precision of lat long seroprevalence data
  tar_target(spatial_distance, data.frame(
    Country_Location   = NA 
  , Region_Location    = 150
  , SubRegion_Location = 50
  , Precise_Location   = 10))
  
  ## Squeeze prior (Jeffrey's being 0.5, 1 -- but we probably want something a bit lighter)
, tar_target(squeezing_prior, c(0.25, 0.5))
  
  ## Model types and tuning parameters
#, tar_target(modeling_methods, c("rf", "gbm"))
, tar_target(modeling_methods, "rf")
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
  , size             = 150))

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
  , size           = 150))

  ## Establish which set of parameters to use
, tar_target(path_to_cov_info, if(fitting_debug){"data/covs_to_keep_debug.csv"}else{"data/covs_to_keep_all.csv"})

)

#### Data processing --------------------------------------------------------------
data_processing_targets <- tar_plan(
  
  ## Intermediate step of joined / cleaned seroprevalence and case data
  tar_target(partially_cleaned_data, clean_data(
    raw_data       = imported_data
  , squeeze_prior  = squeezing_prior
  , africa_regions = africa_regions))
  
  ## Summarize covariate data spatially for the scale of all seroprevalence data
, tar_target(finalized_data, finalize_data(
    all_dat          = partially_cleaned_data
  , spat_dat         = prepared_covariates
  , spatial_distance = spatial_distance
  , covs_to_keep     = path_to_cov_info))

  ## Extract data for model fitting
, tar_target(model_data, 
    finalized_data %>% 
    filter(dataset == "seroprevalence_data") %>% 
    dplyr::select(cleaned_data) %>%
    dplyr::rename(data_for_fitting = cleaned_data))

  ## Quick aside to plot seroprevalence data
, tar_target(sero_data_plot, plot_data(
    model_data          = model_data
  , prepared_covariates = prepared_covariates
  , finalized_data      = finalized_data))

  ## Other data plots
, tar_target(other_data_plots, more_data_plots(
    model_data          = model_data
  , prepared_covariates = prepared_covariates
  , finalized_data      = finalized_data
  , africa_regions      = africa_regions))

)

#### Preparation for Analysis -----------------------------------------------------
analysis_prep_targets <- tar_plan(
  
  ## Split data considering space: generate a test set that is composed of 
  tar_target(splitted_data, split_data_spatially(
    data               = model_data$data_for_fitting[[1]]
  , outer_cell_size_km = 2000
  , target_prop        = 0.20
  , buffer_km          = 50
  , balance_vars       = c("Species", "Outbreak_Numeric")
  , balance_tol        = 0.10
  , x_val              = "Longitude"
  , y_val              = "Latitude"
  , seed               = 10002))
  
  ## Take a look at the spatial partitioning of the training and test set
, tar_target(check_splitted_data, {
    rbind(
      splitted_data$outer_train %>% mutate(type = "training")
    , splitted_data$outer_test %>% mutate(type = "testing")
    ) %>% {
      ggplot(., aes(lon, lat)) + geom_point(aes(colour = type)) +
        scale_colour_brewer(palette = "Dark2")
    }})
  
  ## Build full Africa covaraite set for prediction
, tar_target(Africa_covariate_set, build_full_prediction_set(
    dat          = prepared_covariates
  , species      = c("Cattle", "Goat", "Sheep", "Domestic Mix", "Ruminants")
  , outbreak     = c("Near", "Between") 
  , covs_to_keep = path_to_cov_info
  , fitted_data  = splitted_data$outer_train))
  
  ## Join data for fitting and testing for downstream pipeline steps
, tar_target(model_data_updated, 
             rbind(
               splitted_data$outer_train %>% mutate(data_type = "training", .before = 1)
             , splitted_data$outer_test  %>% mutate(data_type = "test", .before = 1)
             ) %>% relocate(lon, lat, .after = data_type) %>%
               mutate(point_id = seq(n()), .before = 1))

  ## Fold training data
, tar_target(folded_data, fold_data_spatially(
    outer_train  = splitted_data$outer_train
  , n_folds      = 20
  , min_block_n  = 20
  , buffer_km    = 50
  , seed         = 10002
  , cell_km_min  = 1000
  , cell_km_max  = 2000
  , max_iter     = 10))

  ## Take a look at the spatial partitioning of the training folds
, tar_target(check_folded_data, {
    splitted_data$outer_train %>% 
    mutate(point_id = seq(n())) %>% 
    left_join(., purrr::pmap(list(folded_data$rset$splits, folded_data$rset$id)
                    , .f = function(x, y) { tibble(fold_id = y, point_id = x$out_id) }) %>% 
                do.call("rbind", .)) %>% filter(!is.na(fold_id)) %>% { 
                  ggplot(., aes(lon, lat)) + geom_point(aes(colour = fold_id)) }})

  ## Create model "recipe"
, tar_target(model_recipe,
              recipe(y ~ ., data = splitted_data$outer_train) %>%
               ## Some extra safety for factors
               step_string2factor(all_nominal_predictors()) %>%
               step_other(all_nominal_predictors(), threshold = 0.005) %>%
               step_novel(all_nominal_predictors()) %>%
               ## Stripping of very highly correlated predictors and those with low variance
               step_nzv(all_numeric_predictors()) %>%
               step_corr(all_numeric_predictors(), threshold = 0.95) %>%
               ## Center and scale all numeric predictors
               step_center(all_numeric_predictors()) %>%
               step_scale(all_numeric_predictors()) %>%
               ## ID columns not to be used in model fitting
               update_role(block_id, new_role = "id") %>%
               update_role(raw_id, new_role = "id") %>% 
               update_role(lon, new_role = "id") %>%
               update_role(lat, new_role = "id"))

  ## Prep work to build the structures needed for parameter tuning
, tar_target(prepared_tuning, prepare_for_tuning(
    this_quantile = target_quantiles
  , rf_tune_pars  = rf_tune_pars
  , gbm_tune_pars = gbm_tune_pars
  , model_def     = model_recipe
  ), pattern = map(target_quantiles))

  ## Prep for model tuning. Need to jump through some hoops here because all of the pipeline
   ## previously was written to simply call tune::tune_grid. However, this does not work for
   ## a custom metric inside of targets with dynamic branching. So the alternative strategy
   ## used here is to pull out the needed pieces and pass these to a custom function that
   ## pulls out the important guts of tune_grid -- fitting the model to each quantile with
   ## the appropriate pinball loss for all hyperparaters across all CV folds.
, tar_target(prepped_folds       , folded_data$rset)
, tar_target(prepped_workflow_rf , (prepared_tuning %>% filter(Method == "rf")))
, tar_target(prepped_workflow_gbm, (prepared_tuning %>% filter(Method == "gbm")))

  ## For pipeline debugging
, tar_target(prepped_workflow_rf_DEBUG, build_prepped_workflow_rf_DEBUG(pw = prepped_workflow_rf))
, tar_target(prepped_folds_DEBUG, build_prepped_folds_DEBUG(prepped_folds))

)

#### Actual Analysis --------------------------------------------------------------
analysis_targets <- tar_plan(

####
## All steps in order for RF
####
  
  ## First stage of tuning: coarse grid RF
  tar_target(tuned_model_rf, custom_alt_tune_grid(
    tuning.t    = prepped_workflow_rf
  , folds.t     = prepped_folds)
  , pattern = cross(prepped_workflow_rf, prepped_folds)
  , error   = "null")

  ## Second stage of tuning: fine grid for RF around the best set found in the coarse grid search
   ## Extract the single best for each quantile and redo the search over the same folds for all of
   ## the quantiles for this finer grid
, tar_target(second_grid_rf, build_fine_grid(
    coarse_tune = tuned_model_rf
  , grid_size   = 50
  , model       = "rf"))
  
  ## Update workflow for the new grid
, tar_target(prepped_workflow_rf_fine, {
    new_grid <- tibble(
      quantile  = unique(second_grid_rf$quantile)
    , tune_grid = (second_grid_rf %>% split_tibble(., "quantile")))
    prepared_tuning %>% filter(Method == "rf") %>% 
      dplyr::select(-tune_grid) %>%
      left_join(., new_grid)})

  ## Tuning for fine grid
, tar_target(tuned_model_rf_fine, custom_alt_tune_grid(
    tuning.t = prepped_workflow_rf_fine
  , folds.t  = prepped_folds)
  , pattern  = cross(prepped_workflow_rf_fine, prepped_folds)
  , error    = "null")

  ## Now that we have tuned our model we can bring all of this back together and
   ## identify the best set of hyperparameters for each method. Once done, we can
   ## then send this set of parameters in to the function following to update the 
   ## workflow with that set of hyperparamters to use to fit the entire training
   ## set with no withheld data
, tar_target(selected_best_rf, prepped_workflow_rf_fine %>% left_join(. , select_best(tuned_model_rf_fine)))

  ## Create the alt workflow for RF for variable importance for fitting final model with variable importance
, tar_target(rf_wf_for_vi, rf_workflow_for_vi(
    model_def     = model_recipe
  , this_quantile = target_quantiles
  , best_set      = selected_best_rf)
  , pattern = map(target_quantiles))

  ## Fit with the best. Need the best parameter sets and the prepared workflows for each quantile
, tar_target(fitted_model_rf, {
    fit <- fit_model_rf(
      best_set.t = rf_wf_for_vi
    , train_data = splitted_data$outer_train
    , purpose    = "prediction")
    bind_cols(rf_wf_for_vi, fit)
    }, pattern = map(rf_wf_for_vi))

, tar_target(fitted_model_rf_for_VI, {
    fit <- fit_model_rf(
      best_set.t = rf_wf_for_vi
    , train_data = splitted_data$outer_train
    , purpose    = "VI")
    bind_cols(rf_wf_for_vi, fit)
    }, pattern = map(rf_wf_for_vi))

####
## All steps in order for GBM
####

  ## Coarse grid
, tar_target(tuned_model_gbm, 
    custom_alt_tune_grid(
      tuning.t    = prepped_workflow_gbm
    , folds.t     = prepped_folds)
    , pattern = cross(prepped_workflow_gbm, prepped_folds)
    , error   = "null") 

  ## Build fine grid
, tar_target(second_grid_gbm, build_fine_grid(
    coarse_tune = tuned_model_gbm
  , grid_size   = 100
  , model       = "gbm"))

  ## Update workflow for the new grid
, tar_target(prepped_workflow_gbm_fine, {
    new_grid <- tibble(
      quantile = unique(second_grid_gbm$quantile)
    , tune_grid = (second_grid_gbm %>% split_tibble(., "quantile")))
    prepared_tuning %>% filter(Method == "gbm") %>% 
      dplyr::select(-tune_grid) %>%
      left_join(., new_grid)})

  ## Tuning for fine grid
, tar_target(tuned_model_gbm_fine, 
    custom_alt_tune_grid(
      tuning.t    = prepped_workflow_gbm_fine
    , folds.t     = prepped_folds)
    , pattern = cross(prepped_workflow_gbm_fine, prepped_folds)
    , error   = "null")

  ## Identify the best set of hyperparameters
, tar_target(selected_best_gbm, prepped_workflow_gbm_fine %>% left_join(., select_best(tuned_model_gbm_fine)))

  ## Fit with the best set of hyper parameters
, tar_target(fitted_model_gbm, {
    fit <- fit_model_gbm(
      best_set.t = selected_best_gbm
    , train_data = splitted_data$outer_train)
    bind_cols(selected_best_gbm, fit)
    }, pattern = map(selected_best_gbm))

####
## Now that both are fit, join, calculate AOA, and make predictions for full fit
####

## Join together the two fits
#, tar_target(fitted_models       , {bind_rows(fitted_model_rf, fitted_model_gbm)})
#, tar_target(fitted_models_for_VI, {bind_rows(fitted_model_rf_for_VI, fitted_model_gbm)})
 , tar_target(fitted_models       , fitted_model_rf)
#, tar_target(fitted_models_for_VI, {bind_rows(fitted_model_rf_for_VI, fitted_model_gbm)})

)


#### Make predictions from the fitted models ----------------------------------------
prediction_targets <- tar_plan(
  
  ## Make predictions for the full dataset, but make note if they are test or not
  tar_target(model_preds_test, build_predictions_wrapper(
    fitted_model = fitted_models
  , predict_data = model_data_updated
  ), pattern = map(fitted_models))
  
  ## Break up for dynamic branching
, tar_target(prepared_predictions_test, prepare_predictions(
    preds            = model_preds_test
  , points_per_chunk = 20)) 
  
  ## Generate cdfs and pdfs for all data points for all modeling methods
, tar_target(built_cdf_pdf, build_cdf_pdf(
    preds        = prepared_predictions_test
  , debugging    = FALSE
  ), pattern = map(prepared_predictions_test))

  ## Estimates for all training and test data (all empirical data)
, tar_target(distributional_summaries_all, calculate_distributional_summaries(
    dat          = model_data_updated
  , preds        = built_cdf_pdf
  , methods      = modeling_methods
  , known_cats   = FALSE
  , num_out      = 5
  , clust_number = "optimal"))

  ## For dynamic branching build small "chunks" of covariates that cover all of Africa
, tar_target(xy_chunked
             , tibble(
                 chunk = Africa_covariate_set %>%
                   filter(Species == "Cattle") %>%
                   ## irrelevant because this is just an index column and it means nothing for out of sample predictions
                   mutate(chunk_up = floor(index / 250) + 1, raw_id = 1) %>% 
                   split_tibble(., "chunk_up") %>% unname()))

 ## Having issues with jobs being sent with mirai when I send in the whole `distributional_summaries_all`
  ## to prepared_predictions_map so splitting this up, then using pieces
, tar_target(distributional_summaries_rf, distributional_summaries_all %>% filter(Method == "rf"))
, tar_target(cdfmat_rf        , distributional_summaries_rf$cdfmat[[1]])
, tar_target(proto_rf         , distributional_summaries_rf$proto[[1]])
, tar_target(seps_rf          , distributional_summaries_rf$seps[[1]])
, tar_target(clusters_rf      , distributional_summaries_rf$clusters[[1]])
, tar_target(dist_from_lin_rf , distributional_summaries_rf$dist_from_lin[[1]])
, tar_target(distributional_summaries_gbm, distributional_summaries_all %>% filter(Method == "gbm"))
, tar_target(cdfmat_gbm       , distributional_summaries_gbm$cdfmat[[1]])
, tar_target(proto_gbm        , distributional_summaries_gbm$proto[[1]])
, tar_target(seps_gbm         , distributional_summaries_gbm$seps[[1]])
, tar_target(clusters_gbm     , distributional_summaries_gbm$clusters[[1]])
, tar_target(dist_from_lin_gbm, distributional_summaries_gbm$dist_from_lin[[1]])

  ## Estimated groupings for the empirical data, summarized in a few ways
, tar_target(distribution_exploration, explore_estimated_distributions(
    dist_sum = rbind(clusters_rf, clusters_gbm)
  , raw_dat  = (partially_cleaned_data %>% filter(dataset == "seroprevalence_data") %>% pull(cleaned_data))[[1]]))

  ## Make predictions for entire map, but do so a chunk at a time and only save the 
   ## summarized output for memory considerations
, tar_target(prepared_predictions_map_rf, out_of_data_est_wrapper(
    preds        = fitted_model_rf
  , pred_clusts  = distributional_summaries_all$clusters[[1]]
  , predict_data = xy_chunked
  , cdfmat       = cdfmat_rf
  , proto        = proto_rf
  , seps         = seps_rf
  , Method       = "rf")
  , pattern = map(xy_chunked)
  , error = "null")

, tar_target(prepared_predictions_map_gbm, out_of_data_est_wrapper(
    preds        = fitted_model_gbm
  , predict_data = xy_chunked
  , cdfmat       = cdfmat_gbm
  , proto        = proto_gbm
  , seps         = seps_gbm
  , Method       = "gbm")
  , pattern = map(xy_chunked)
  , error = "null")

  ## And then join together
, tar_target(prepared_predictions_map,
  # rbind(prepared_predictions_map_rf, prepared_predictions_map_gbm)
    prepared_predictions_map_rf)

  ## adding coordinates for plotting
, tar_target(predictions_map, join_data_to_predictions_map(
    pred_map = prepared_predictions_map
  , cov_set  = Africa_covariate_set))

)


#### Model diagnostics --------------------------------------------------------------
diagnosis_targets <- tar_plan(
  
  ## Calculate area of applicability
  tar_target(aoa_envelope, {
    apply(modeling_methods %>% matrix(), 1, FUN = function(x) {
      compute_aoa(
        model_fit           = (fitted_models_for_VI %>% filter(Method == x, quantile == 0.5) %>% pull(fitted_model))[[1]] 
      , training_data       = splitted_data$outer_train
      , prediction_data.all = Africa_covariate_set
      , method              = x
        ## Being rather conservative here
      , threshold_p         = 0.80
      )}) %>% do.call("rbind", .)})
  
  ## Bit of an aside to plot the AOA for a given covariate
, tar_target(AOA_map, plot_AOA(
    env        = aoa_envelope
  , cov_levels = c(Species = "Cattle", Outbreak_Numeric = "Near")
  , target_cov = "Temperature_Seasonality"))
  
  ## Calculate continuous ranked probability score for test data
, tar_target(crps_outcomes, generate_crps_metric(
    dat   = model_data_updated %>% filter(data_type == "test")
  , preds = built_cdf_pdf))

  ## Calculate variable importance and partial dependence patterns for the top few variables
, tar_target(variable_importance, calculate_variable_importance(
    fitted_model = fitted_models_for_VI
  , dat          = model_data_updated
  , num_vars     = 10) 
  , pattern = map(fitted_models_for_VI))

  ## Comparison of the shapes of the partial dependence plots between methods and among quantiles
, tar_target(variable_importance_among, compare_vi(variable_importance = variable_importance))

)

#### Plot outputs -----------------------------------------------------------------
plotting_targets <- tar_plan(
  
  ## Only of minimal interest for real data with lots of covaraites, but leaving this
   ## here as a holdover from the simple simulation dev model in case it happens to
   ## be of interest
  tar_target(plotted_cor, plot_cor(
    preds           = model_preds_test
  , target_cov      = c("Mean_Temperature_of_Driest_Quarter", "Precipitation_Seasonality")
  , target_quantile = target_quantiles[c(5, 8)]))

  ## Plot map of predicted clusters by modeling method
   ## NOTE: clusters NUMBERS can differ by method, need to look at shape and
   ## potentially modify the correspondence between the two methods by hand
    ## *could* potentially return to this and think about automated unifying
, tar_target(plotted_map, plot_map(
    preds      = predictions_map
  , aoa        = aoa_envelope
  , dat        = model_data_updated %>% filter(data_type == "training")
  , cov_levels = c(Species = "Cattle", Outbreak_Numeric = "Between")))

)

#### Save Outputs -----------------------------------------------------------------
write_targets <- tar_plan(
 
  ## Put together a report composed of all of the model evaluation figures 
  tar_target(report, build_report(
    distsummary = distributional_summaries_all
  , viacross    = variable_importance_among
  , corrplot    = plotted_cor
  , aoamap      = AOA_map
  , mapplot     = plotted_map
  , outpath     = "outputs/report.pdf"
  , overwrite   = TRUE)
  , format  = "file")

)

## List of targets ----------------------------------------------------------------

list(
  data_input_targets
, parameter_targets
, data_processing_targets
, analysis_prep_targets
, analysis_targets
, prediction_targets
, diagnosis_targets
, plotting_targets
, write_targets
)
