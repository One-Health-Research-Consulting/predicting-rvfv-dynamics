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

## Notes / Previous Commits / Possible ToDos --------------------------------------

## 1) For simulation data and model dev see commit prior to October 7, code has 
 ## diverged from that simulated data structure.
  ## *Should probably have a simulation branch*

## 2) For multi-method fits see commit prior to Dec 8. Not hard to recover this code
 ## if we want to go back to multiple methods.
  ## *Should probably have a branch*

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
   ## NOTE: lots of these data are not actually used in the pipeline, but leaving for now
  tar_target(data_sources, c(
    "africa_country_codes"
  , "correcting_ADM1_names_sero"
  , "correcting_ADM1_names_cases"
  , "Africa_administrative_boundaries_wa"
  , "Africa_country_boundaries_wa"
  , "seroprevalence_data"
  , "case_data_bron"
  , "rvf_outbreaks_wahis"
  , "human_cases"
  , "country_epidemics"))
  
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
  
  ## Scale to fit on ('logit' or 'prob')
  tar_target(fitting_scale, "prob")
  
  ## Whether or not to include lat and lon as covariates
, tar_target(use_lat_lon, TRUE)

  ## All weightings for tail values for upper quantiles (see custom_alt_tune_grid for details)
, tar_target(lambdas, c(0))

  ## desired weighting of the above lambda vector to select out for model fitting and everything
   ## downstream from that
  ## NOTE: lambdas used for hyperparameter tuning, need to pick one for selecting best hyper for model fitting
, tar_target(lambda_selected, 0)
  
  ## radius from each level of precision of lat long seroprevalence data
   ## NOTE: alternatively, could assign a lower weight to bigger areas but use the same scale of covariates
, tar_target(spatial_distance, data.frame(
    Country_Location   = NA 
  , Region_Location    = 150
  , SubRegion_Location = 50
  , Precise_Location   = 10))
  
  ## Squeeze prior (Jeffrey's being 0.5, 1 -- but we probably want something a bit lighter)
   ## NOTE: only used if fitting on the logit scale to avoid -Inf, 0s left 0 if fitting on prob scale
, tar_target(squeezing_prior, c(0.125, 0.25))
  
  ## Model types and tuning parameters
, tar_target(modeling_methods, "rf")
, tar_target(target_quantiles, c(0.02, 0.05, seq(0.1, 0.9, by = 0.1), 0.95, 0.98, 0.99, 0.995))
, tar_target(rf_tune_pars, data.frame(
    ## Number of trees for the Random Forest fit
    ## More trees = [theoretically] better fit, longer runtime
    tree_min         = 1000  
  , tree_max         = 5000
    ## Number of random variables to use to split the tree
     ## features to sample at each split -- Higher = more flexible
  , mtry_min         = 2
  , mtry_max         = 40
    ## Min number of obs per leaf -- Higher = more smoothing
  , minn_min         = 1    ## Minimum number of points in a node for the node to split
  , minn_max         = 40
    ## sample proportion (see ?sample_prop) maybe roughly between 0.4 and 0.9
  , samp_min         = 0.4
  , samp_max         = 0.9
    ## how deep trees can grow -- too low can lead to underfitting
  , depth_min        = 8
  , depth_max        = 40
    ## Actual number of hyperparameter sets
  , size             = 300))

  ## Establish which set of parameters to use
, tar_target(path_to_cov_info, if(fitting_debug){"data/covs_to_keep_debug.csv"}else{"data/covs_to_keep_all.csv"})

)

#### Data processing --------------------------------------------------------------
data_processing_targets <- tar_plan(
  
  ## Intermediate step of joined / cleaned seroprevalence and case data
  tar_target(partially_cleaned_data, clean_data(
    raw_data       = imported_data
  , squeeze_prior  = squeezing_prior
  , africa_regions = africa_regions
  , fitting_scale  = fitting_scale))
  
  ## Summarize covariate data spatially for the scale of all seroprevalence data
, tar_target(finalized_data, finalize_data(
    all_dat          = partially_cleaned_data
  , spat_dat         = prepared_covariates
  , spatial_distance = spatial_distance
  , covs_to_keep     = path_to_cov_info))

  ## Extract data for model fitting
, tar_target(model_data, {
    a <- finalized_data %>% 
    filter(dataset == "seroprevalence_data") %>% 
    dplyr::select(cleaned_data) %>%
    unnest(cleaned_data) %>%
    mutate(case_wt = frequency_weights(N), .before = N) %>%
    rename(lon = Longitude, lat = Latitude)
    
    tibble(data_for_fitting = a %>% list())
    })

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
  , outer_cell_size_km = 500
  , target_prop        = 0.20
  , buffer_km          = 0
  , balance_vars       = c("Species", "Outbreak_Numeric")
  , balance_tol        = 0.10
  , x_val              = "lon"
  , y_val              = "lat"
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
  , model_dat    = model_data$data_for_fitting[[1]]
  , species_list = unique(model_data$data_for_fitting[[1]]$Species) %>% as.character()
  , species      = "All"
  , covs_to_keep = path_to_cov_info))
  
  ## Join data for fitting and testing for downstream pipeline steps
, tar_target(model_data_updated, 
             rbind(
               splitted_data$outer_train %>% mutate(data_type = "training", .before = 1)
             , splitted_data$outer_test  %>% mutate(data_type = "test", .before = 1)
             ) %>% relocate(lon, lat, .after = data_type) %>%
               mutate(point_id = seq(n()), .before = 1))

  ## Fold training data
, tar_target(folded_data, fold_data_spatially_ss(
    outer_train  = splitted_data$outer_train
  , n_folds      = 12
  , min_block_n  = 20
  , buffer_km    = 50
  , seed         = 10003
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
, tar_target(model_recipe, {
              modrec <- recipe(y ~ ., data = splitted_data$outer_train) %>%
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
               update_role(raw_id, new_role = "id") 
             
             if (!use_lat_lon) {
               modrec %<>% update_role(lon, new_role = "id") %>%
                 update_role(lat, new_role = "id")
             }
              modrec
            })

  ## Build the hyperparameter grid
, tar_target(hyperparam_grid, build_hyperparameter_grid(
    rf_tune_pars = rf_tune_pars
  , grid_path    = "data/hypergrid"
  , overwrite    = FALSE
  , seed         = 8849422))

  ## Prep work to build the structures needed for parameter tuning
, tar_target(prepared_tuning, prepare_for_tuning(
    all_quantiles = target_quantiles
  , model_def     = model_recipe
  , hypergrid     = hyperparam_grid$rf_grid[[1]]))

  ## Prep for model tuning. Need to jump through some hoops here because all of the pipeline
   ## previously was written to simply call tune::tune_grid. However, this does not work for
   ## a custom metric inside of targets with dynamic branching. So the alternative strategy
   ## used here is to pull out the needed pieces and pass these to a custom function that
   ## pulls out the important guts of tune_grid -- fitting the model to each quantile with
   ## the appropriate pinball loss for all hyperparaters across all CV folds.
, tar_target(prepped_folds       , folded_data$rset)
, tar_target(prepped_workflow_rf , (prepared_tuning %>% filter(Method == "rf")))

  ## Split up for better parallel processing
, tar_target(prepped_workflow_only, prepped_workflow_rf %>% dplyr::select(-tune_grid))
, tar_target(hyper_grid, prepped_workflow_rf$tune_grid[[1]] %>% 
               mutate(index = seq(n()), chunk_up = floor(index / 10) + 1) %>%
               split_tibble(., "chunk_up"))

)

#### Actual Analysis --------------------------------------------------------------
analysis_targets <- tar_plan(

####
## All modeling steps in order
####
  
  ## First stage of tuning: coarse grid RF
  tar_target(tuned_model_rf_files, custom_alt_tune_grid(
    tuning.t      = prepped_workflow_rf
  , folds.t       = prepped_folds
  , grid.t        = hyper_grid
  , round         = "coarse"
  , fitting_scale = fitting_scale
  , use_lat_lon   = use_lat_lon
  , lambdas       = lambdas
  , hypergrid_id  = hyperparam_grid$grid_id
  , outpath       = "outputs/coarse_grid_tuning"
  , overwrite     = FALSE)
  , pattern       = cross(prepped_folds, hyper_grid)
  , error         = "null"
  , format        = "file")
  
 , tar_target(tuned_model_rf, { purrr::map(tuned_model_rf_files, .f = function(x){readRDS(x)}) %>% bind_rows() })

  ## Second stage of tuning: fine grid for RF around the best set *for each quantile* found in the 
   ## coarse grid search. In the coarse grid search we extract all quantiles for each fit over the
   ## same hyperparameter grid. However, now at this point we hone into the unique hyperparameter
   ## set *for each quantile* to optimize fitting for each individual quantile so that we can get the
   ## best overall fitted cdf
, tar_target(second_grid_rf, build_fine_grid(
    coarse_tune = tuned_model_rf
  , grid_size   = 20) %>% 
    rowwise() %>%
    mutate(sample.fraction = min(sample.fraction, 0.98)))
  
  ## Update workflow for the new grid
, tar_target(prepped_workflow_rf_fine, {
    new_grid <- tibble(
      quantile  = unique(second_grid_rf$quantile)
    , tune_grid = (second_grid_rf %>% split_tibble(., "quantile")))
    prepared_tuning %>% 
      filter(Method == "rf") %>% 
      dplyr::select(-tune_grid) %>%
      unnest("quantile") %>%
      left_join(., new_grid)})

  ## Tuning for fine grid
, tar_target(tuned_model_rf_fine_files, custom_alt_tune_grid(
    tuning.t      = prepped_workflow_rf_fine
  , folds.t       = prepped_folds
  , grid.t        = NULL
  , round         = "fine"
  , fitting_scale = fitting_scale
  , use_lat_lon   = use_lat_lon
  , lambdas       = NULL
  , hypergrid_id  = hyperparam_grid$grid_id
  , outpath       = "outputs/fine_grid_tuning"
  , overwrite     = FALSE)
  , pattern       = cross(prepped_workflow_rf_fine, prepped_folds)
  , error         = "null"
  , format        = "file")

, tar_target(tuned_model_rf_fine, { purrr::map(tuned_model_rf_fine_files, .f = function(x){readRDS(x)}) %>% bind_rows() })

  ## Now that we have tuned our model we can bring all of this back together and
   ## identify the best set of hyperparameters for each method. Once done, we can
   ## then send this set of parameters in to the function following to update the 
   ## workflow with that set of hyperparamters to use to fit the entire training
   ## set with no withheld data
, tar_target(selected_best_rf, select_best(tuned_model_rf_fine))
, tar_target(best_for_prediction, selected_best_rf %>% filter(lambda == lambda_selected))

  ## Parameter set for CDF calibration
 , tar_target(cdf_parameters, expand.grid(
    smooth_zeros      = c(TRUE, FALSE)
  , smoothness_adjust = seq(1, 3, by = 0.5)
  , start_k           = seq(5, 11, by = 2)
  , sero_at_zero      = c(0.0001, 0.00001, 0.000001, 0.0000001)
  , second_sero       = seq(0.001, 0.004, by = 0.001)) %>% 
    filter(!(smooth_zeros == FALSE & smoothness_adjust > 1)))

   ## Predictions per fold to be the predictions for the CDF calibration
 , tar_target(fold_level_predictions, generate_fold_level_predictions(
    best_set.t       = selected_best_rf %>% filter(lambda == lambda_selected)
  , folds.t          = prepped_folds
  , workfl           = prepped_workflow_rf$workflow
  , use_lat_lon      = use_lat_lon
  , fitting_scale    = fitting_scale)
  , pattern          = map(prepped_folds))

, tar_target(calibrated_cdf_parameters, calibrate_cdf_parameters(
    preds         = fold_level_predictions
  , cdf_params    = cdf_parameters
  , fitting_scale = fitting_scale
  , nbins         = 30
  ), pattern      = map(cdf_parameters))

, tar_target(best_cdf_param_set, {
    calibrated_cdf_parameters %>% 
    group_by(method, penalty) %>% 
    arrange(loss) %>% mutate(ord = seq(n())) %>% 
    group_by(smooth_zeros, smoothness_adjust, start_k, sero_at_zero, second_sero) %>% 
    summarize(mean_ord = mean(ord)) %>% arrange(mean_ord) %>% ungroup() %>% 
    dplyr::slice(1) %>% dplyr::select(-mean_ord)})

  ## Create the alt workflow for RF for variable importance for fitting final model with variable importance
   ## NOTE!! REMAKE for singular workflow, don't need one per quantile
, tar_target(rf_wf_for_vi, rf_workflow_for_vi(
    model_def     = model_recipe
  , best_set      = selected_best_rf))

  ## Fit with the best. Need the best parameter sets and the prepared workflows for each quantile
, tar_target(fitted_model_rf_files, 
    fit_model_rf(
      best_set.t    = selected_best_rf
    , train_data    = splitted_data$outer_train
    , workfl        = prepped_workflow_rf$workflow
    , purpose       = "evaluation"
    , fitting_scale = fitting_scale
    , use_lat_lon   = use_lat_lon
    , hypergrid_id  = hyperparam_grid$grid_id
    , outpath       = "outputs/fitted_models"
    , overwrite     = FALSE)
    , pattern       = map(selected_best_rf)
    , error         = "null"
    , format        = "file")

  ## Fit with adjusted model for prediction without Outbreak_Numeric
, tar_target(fitted_model_rf_for_prediction_files, 
    fit_model_rf(
      best_set.t    = best_for_prediction
    , train_data    = model_data$data_for_fitting[[1]]
    , workfl        = prepped_workflow_rf$workflow
    , purpose       = "prediction"
    , fitting_scale = fitting_scale
    , use_lat_lon   = use_lat_lon
    , hypergrid_id  = hyperparam_grid$grid_id
    , outpath       = "outputs/fitted_models"
    , overwrite     = FALSE)
    , pattern       = map(best_for_prediction)
    , error         = "null"
    , format        = "file")

  ## Fit with adjusted model for variable importance
, tar_target(fitted_model_rf_for_VI_files, 
    fit_model_rf(
      best_set.t    = rf_wf_for_vi
    , train_data    = splitted_data$outer_train
    , workfl        = NULL
    , purpose       = "VI"
    , fitting_scale = fitting_scale
    , use_lat_lon   = use_lat_lon
    , hypergrid_id  = hyperparam_grid$grid_id
    , outpath       = "outputs/fitted_models"
    , overwrite     = FALSE)
    , pattern       = map(rf_wf_for_vi)
    , error         = "null"
    , format        = "file")

## Join together fits if multiple method or rename if one method
 , tar_target(fitted_models_for_evaluation, filter_models(fitted_model_rf_files, lambda_selected, fitting_scale))
 , tar_target(fitted_models_for_prediction, filter_models(fitted_model_rf_for_prediction_files, lambda_selected, fitting_scale))
 , tar_target(fitted_models_for_VI        , filter_models(fitted_model_rf_for_VI_files, lambda_selected, fitting_scale))

)


#### Make predictions from the fitted models ----------------------------------------
prediction_targets <- tar_plan(
  
  ## Make predictions for the full dataset, but make note if they are test or not
  tar_target(model_preds_evaluation, predict_model(
    fitted_model_tib = fitted_models_for_evaluation
  , predict_data     = model_data_updated
  ), pattern         = map(fitted_models_for_evaluation))
  
  ## Break up for dynamic branching
, tar_target(prepared_predictions_evaluation, prepare_predictions(
    preds            = model_preds_evaluation
  , points_per_chunk = 20)) 
  
  ## Generate cdfs and pdfs for all data points for all modeling methods
, tar_target(built_cdf_pdf, build_cdf_pdf(
    preds             = prepared_predictions_evaluation
  , fitting_scale     = fitting_scale
  , smooth_zeros      = best_cdf_param_set$smooth_zeros
  , smoothness_adjust = best_cdf_param_set$smoothness_adjust
  , sero_at_zero      = best_cdf_param_set$sero_at_zero
  , second_sero       = best_cdf_param_set$second_sero
  , start_k           = best_cdf_param_set$start_k
  , debugging         = FALSE
  ), pattern          = map(prepared_predictions_evaluation))

  ## Estimates for all training and test data (all empirical data)
, tar_target(distributional_summaries_all, calculate_distributional_summaries(
    dat          = model_data_updated
  , preds        = built_cdf_pdf
  , methods      = modeling_methods
  , known_cats   = FALSE
  , num_out      = 5
  , clust_number = "optimal"))

  ## For dynamic branching build small "chunks" of covariates that cover all of Africa
, tar_target(xy_chunked, tibble(
                 chunk = Africa_covariate_set %>%
                   mutate(N_as_pred = log(100), Outbreak_Numeric = NA) %>%
                   mutate(y = NA, .after = index) %>%
                   ## irrelevant because this is just an index column and it means nothing for out of sample predictions
                   mutate(chunk_up = floor(index / 250) + 1, raw_id = 1, .after = index) %>% 
                   split_tibble(., "chunk_up") %>% unname()))

 ## Having issues with jobs being sent with mirai when I send in the whole `distributional_summaries_all`
  ## to prepared_predictions_map so splitting this up, then using pieces
, tar_target(distributional_summaries_rf, distributional_summaries_all %>% filter(Method == "rf"))
, tar_target(cdfmat_rf        , distributional_summaries_rf$cdfmat[[1]])
, tar_target(proto_rf         , distributional_summaries_rf$proto[[1]])
, tar_target(seps_rf          , distributional_summaries_rf$seps[[1]])
, tar_target(clusters_rf      , distributional_summaries_rf$clusters[[1]])
, tar_target(dist_from_lin_rf , distributional_summaries_rf$dist_from_lin[[1]])

  ## Estimated groupings for the empirical data, summarized in a few ways
, tar_target(distribution_exploration, explore_estimated_distributions(
    dist_sum = clusters_rf
  , raw_dat  = (partially_cleaned_data %>% filter(dataset == "seroprevalence_data") %>% pull(cleaned_data))[[1]]))

  ## Make predictions for entire map, but do so a chunk at a time and only save the 
   ## summarized output for memory considerations
, tar_target(prepared_predictions_map_rf, out_of_data_est_wrapper(
    preds              = fitted_models_for_prediction
  , pred_clusts        = distributional_summaries_all$clusters[[1]]
  , predict_data       = xy_chunked
  , cdfmat             = cdfmat_rf
  , proto              = proto_rf
  , seps               = seps_rf
  , best_cdf_param_set = best_cdf_param_set
  , fitting_scale      = fitting_scale
  , Method             = "rf")
  , pattern            = map(xy_chunked)
  , error              = "null")

  ## Join together multiple methods if being used or rename
, tar_target(prepared_predictions_map, prepared_predictions_map_rf)

  ## As an alternative to the CDF method, fit the PCA to the raw fitted quantiles
, tar_target(pcas, run_pca(quants = prepared_predictions_map))

  ## adding coordinates for plotting
, tar_target(predictions_map, join_data_to_predictions_map(
    pred_map = prepared_predictions_map
  , pcas     = pcas
  , cov_set  = Africa_covariate_set))

)


#### Model diagnostics --------------------------------------------------------------
diagnosis_targets <- tar_plan(
  
  ## Calculate area of applicability
  tar_target(aoa_envelope, {
    ## If multiple methods check aoa for both / same code works for one method only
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
  
  ## Calculate PIT from fitted CDFs for test data
, tar_target(pit_outcomes, generate_pit_metric(
    dat         = model_data_updated %>% filter(data_type == "test") 
  , preds       = built_cdf_pdf
  , all_dat     = Africa_covariate_set %>% filter(Species == "Cattle", Outbreak_Numeric == "Near")))

  ## Calculate variable importance and partial dependence patterns for the top few variables
, tar_target(variable_importance, calculate_variable_importance(
    fitted_model = fitted_models_for_VI
  , dat          = model_data_updated
  , num_vars     = 10) 
  , pattern      = map(fitted_models_for_VI))

  ## Comparison of the shapes of the partial dependence plots between methods and among quantiles
, tar_target(variable_importance_among, compare_vi(variable_importance = variable_importance))

, ## Summarizing case data into H3 hex regions and adding cases for one form of validation
  tar_target(prepped_preds, prep_preds_for_validation(
    predictions   = predictions_map[[1]]
  , cases         = (finalized_data %>% filter(dataset == "human_cases") %>% pull(cleaned_data))[[1]]
  , animal_cases  = (finalized_data %>% filter(dataset == "rvf_outbreaks_wahis") %>% pull(raw_data))[[1]]
  , path_to_hexes = "data/region_hexes.Rds"))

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

 ## Series of validation plots
, tar_target(validation_figures, plot_validation(prepped_preds = prepped_preds))

 ## And a crosstalk html widget for fun visualizations, somewhat for ease of data
  ## exploration, but mostly for sharing results
, tar_target(crosstalk_figure, create_crosstalk_figure(
    prepped_preds = prepped_preds
 # , axis_type    = "PC1_PC2"
  , axis_type     = "cdf_mean_cdf_var"
  , case_type     = "human"
  , outpath       = "outputs/html_widget/rvf_crosstalk_explorer.html"))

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
  , valplot     = validation_figures
  , outpath     = "outputs/report.pdf"
  , overwrite   = TRUE)
  , format      = "file")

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
