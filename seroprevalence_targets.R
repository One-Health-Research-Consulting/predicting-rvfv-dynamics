################################################################################
### Project build script                                                     ###
################################################################################

## Notes ---------------------------------------------------------------------------

## 1) For further description about each target see docs/REMIT_Code_Walkthrough.docx

## 2) Due to a series of issues in using tune::tune_grid() and the custom pinball metric,
 ## targets, and dynamic branching, the current workflow is built without full
 ## reliance on the tidymodels ecosystem 

## 3) For simulation data and model dev see commit prior to October 7, 2025 code has 
 ## diverged from that simulated data structure.
 ## *Should probably have a simulation branch*

## 4) For multi-method fits see commit prior to December 8, 2025. 
 ## Not hard to recover this code if we want to go back to multiple methods.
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
  tar_target(data_sources, c(
    "africa_country_codes"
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

  ## Vector of quantiles to fit
, tar_target(target_quantiles, c(0.02, 0.05, seq(0.1, 0.9, by = 0.1), 0.95, 0.98, 0.99, 0.995))

  ## Lower and upper bounds for all QRF tuning parameters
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
  , size             = 250))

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
    tibble(data_for_fitting = a %>% list())})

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
  
  ## Split data considering space: generate a test set that is composed of 20% of the data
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
    , splitted_data$outer_test %>% mutate(type = "testing")) %>% {
      ggplot(., aes(lon, lat)) + geom_point(aes(colour = type)) +
        scale_colour_brewer(palette = "Dark2")}})
  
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
             , splitted_data$outer_test  %>% mutate(data_type = "test", .before = 1)) %>% 
               relocate(lon, lat, .after = data_type) %>%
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

  ## data with fold ID
, tar_target(train_data_with_fold_id, {
    splitted_data$outer_train %>% 
    ## NOTE: From here on out "point_id" references the training data in sequence 
     ## While "raw_id" references the complete dataset before the test data was removed
     ## For the most part, I attempted to us "raw_id" throughout as the identifying column to link things,
     ## though point_id may have trickled through in places
    mutate(point_id = seq(n())) %>% 
    left_join(., purrr::pmap(list(folded_data$rset$splits, folded_data$rset$id)
                             , .f = function(x, y) { tibble(fold_id = y, point_id = x$out_id) }) %>% 
                do.call("rbind", .)) %>% filter(!is.na(fold_id))})

  ## Take a look at the spatial partitioning of the training folds
, tar_target(check_folded_data, {train_data_with_fold_id %>% { ggplot(., aes(lon, lat)) + geom_point(aes(colour = fold_id)) }})

  ## Extract the assigned block for each data point, then bootstrap the data and finally
   ## recreate the folds
, tar_target(folded_data_boot, bootstrap_data(
    dat      = train_data_with_fold_id
  , num_boot = 6))

  ## And folds completely unpacked across bootstraps for parallel processing
, tar_target(folded_data_boot_unpacked, folded_data_boot %>% dplyr::select(-raw_ids) %>% unnest(folded_data))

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
             if (!use_lat_lon) { modrec %<>% update_role(lon, new_role = "id") %>% update_role(lat, new_role = "id") }
              modrec })

  ## Build the hyperparameter grid
, tar_target(hyperparam_grid, build_hyperparameter_grid(
    rf_tune_pars = rf_tune_pars
  , grid_path    = "data/hypergrid"
  , overwrite    = FALSE
  , seed         = 1227322))

  ## Prep work to build the structures needed for parameter tuning
, tar_target(prepared_tuning, prepare_for_tuning(
    all_quantiles = target_quantiles
  , model_def     = model_recipe
  , hypergrid     = hyperparam_grid$rf_grid[[1]]))

  ## Split up for better parallel processing
, tar_target(prepped_workflow_only, prepared_tuning %>% dplyr::select(-tune_grid))

  ## Split up for better parallel processing
, tar_target(hyper_grid, prepared_tuning$tune_grid[[1]] %>% 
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
    tuning.t      = prepped_workflow_only
  , folds.t       = folded_data_boot_unpacked
  , grid.t        = hyper_grid
  , round         = "coarse"
  , fitting_scale = fitting_scale
  , use_lat_lon   = use_lat_lon
  , lambdas       = lambdas
  , hypergrid_id  = hyperparam_grid$grid_id
  , outpath       = "outputs/coarse_grid_tuning"
  , overwrite     = FALSE)
  , pattern       = cross(folded_data_boot_unpacked, hyper_grid)
  , error         = "null"
  , format        = "file")
  
   ## Join all of the saved tuned_model_rf_files Rds files
 , tar_target(tuned_model_rf, { purrr::map(tuned_model_rf_files, .f = function(x){readRDS(x)}) %>% bind_rows() })

  ## Second stage of tuning: fine grid for RF around the best set *for each quantile* found in the 
   ## coarse grid search. In the coarse grid search we extract all quantiles for each fit over the
   ## same hyperparameter grid. However, now at this point we hone into the unique hyperparameter
   ## set *for each quantile* to optimize fitting for each individual quantile so that we can get the
   ## best overall fitted cdf
, tar_target(second_grid_rf, build_fine_grid(
    coarse_tune = tuned_model_rf
  , grid_size   = 8) %>% 
    rowwise() %>%
    mutate(sample.fraction = min(sample.fraction, 0.98)) %>%
    ungroup() %>%
    nest(tune_grid = -bootid))

  ## folded data and tuning grid for fine tuning
, tar_target(folded_data_boot_for_fine, { folded_data_boot %>% left_join(second_grid_rf) %>% unnest(folded_data) })
  
  ## Tuning for fine grid
, tar_target(tuned_model_rf_fine_files, custom_alt_tune_grid(
    tuning.t      = prepped_workflow_only %>% dplyr::select(-quantile)
  , folds.t       = folded_data_boot_for_fine
  , grid.t        = NULL
  , round         = "fine"
  , fitting_scale = fitting_scale
  , use_lat_lon   = use_lat_lon
  , lambdas       = NULL
  , hypergrid_id  = hyperparam_grid$grid_id
  , outpath       = "outputs/fine_grid_tuning"
  , overwrite     = FALSE)
  , pattern       = map(folded_data_boot_for_fine)
  , error         = "null"
  , format        = "file")

  ## Join all of the saved tuned_model_rf_fine_files Rds files
, tar_target(tuned_model_rf_fine, { purrr::map(tuned_model_rf_fine_files, .f = function(x){readRDS(x)}) %>% bind_rows() })

  ## Now that we have tuned our model we can bring all of this back together and
   ## identify the best set of hyperparameters for each method. Once done, we can
   ## then send this set of parameters in to the function following to update the 
   ## workflow with that set of hyperparamters to use to fit the entire training
   ## set with no withheld data
, tar_target(selected_best_rf, {
   best.t <- select_best(loss_measures = tuned_model_rf_fine)
   best.t %>% left_join(., folded_data_boot %>% dplyr::select(-folded_data))})

  ## Of all tuning with all lambda, just extract out lambda_selected
, tar_target(best_for_prediction, selected_best_rf %>% filter(lambda == lambda_selected))

  ## Parameter set for CDF calibration
 , tar_target(cdf_parameters, expand.grid(
    smooth_zeros      = c(TRUE, FALSE)
  , smoothness_adjust = seq(1.5, 3, by = 0.5)
  , start_k           = seq(7, 11, by = 2)
  , sero_at_zero      = c(0.0001, 0.00001, 0.000001, 0.0000001)
  , second_sero       = seq(0.001, 0.006, by = 0.001)) %>% 
    filter(!(smooth_zeros == FALSE & smoothness_adjust > 1)) %>%
    as.data.frame() %>%
    mutate(index = seq(n())) %>%
    mutate(chunk_up = floor(index / 30) + 1) %>% 
    split_tibble(., "chunk_up") %>% unname())

   ## folded data and tuning grid for fine tuning
, tar_target(folded_data_boot_for_preds, {
    folded_data_boot_unpacked %>% 
    left_join(best_for_prediction %>% dplyr::select(-raw_ids) %>% nest(pars = -bootid)) })

   ## Predictions per fold to be the predictions for the CDF calibration
, tar_target(fold_level_predictions, generate_fold_level_predictions(
    folds.t          = folded_data_boot_for_preds
  , workfl           = prepped_workflow_only$workflow
  , use_lat_lon      = use_lat_lon
  , fitting_scale    = fitting_scale)
  , pattern          = map(folded_data_boot_for_preds))

   ## Further data structure building for parallel processing
, tar_target(fold_level_predictions_for_parallel, {
    fold_level_predictions %>% bind_rows() %>%
    group_by(raw_id, Quantile) %>%
    mutate(raw_id_seq = seq(n())) %>%
    rowwise() %>%
    mutate(raw_id_new = paste(raw_id, raw_id_seq, sep = "-"), .after = raw_id) %>% 
    ungroup() %>%
    dplyr::select(-raw_id_seq) %>%
    split_tibble(., "bootid") })

  ## Do the cdf construction and PIT calculation for CDF calibration
, tar_target(calibrated_cdf_parameters, calibrate_cdf_parameters(
    preds             = fold_level_predictions_for_parallel
  , cdf_params        = cdf_parameters
  , fitting_scale     = fitting_scale
  , nbins             = 30
  , uni_point_id_name = "raw_id_new")
  , pattern           = cross(fold_level_predictions_for_parallel, cdf_parameters))

  ## Determine the best set of tuning knobs for cdf fitting
, tar_target(best_cdf_param_set, {
    calibrated_cdf_parameters %>% 
    group_by(bootid, method, penalty) %>% 
    arrange(loss) %>% 
    mutate(ord = seq(n())) %>% 
    group_by(bootid, smooth_zeros, smoothness_adjust, start_k, sero_at_zero, second_sero) %>% 
    summarize(mean_ord = mean(ord)) %>% 
    arrange(mean_ord) %>% 
    group_by(bootid) %>% 
    dplyr::slice(1) %>% 
    dplyr::select(-mean_ord)})

  ## Fit with the best. Need the best parameter sets and the prepared workflows for each quantile
, tar_target(fitted_model_rf_files, 
    fit_model_rf(
      best_set.t    = selected_best_rf
    , train_data    = splitted_data$outer_train
    , workfl        = prepped_workflow_only$workflow
    , purpose       = "evaluation"
    , model_def     = NULL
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
    , train_data    = splitted_data$outer_train
    , workfl        = prepped_workflow_only$workflow
    , purpose       = "prediction"
    , model_def     = NULL
    , fitting_scale = fitting_scale
    , use_lat_lon   = use_lat_lon
    , hypergrid_id  = hyperparam_grid$grid_id
    , outpath       = "outputs/fitted_models"
    , overwrite     = FALSE)
    , pattern       = map(best_for_prediction)
    , error         = "null"
    , format        = "file")

  ## Extract out just the model fitted to the main dataset for VI, not all bootstraps
, tar_target(selected_best_rf_for_VI, selected_best_rf %>% filter(bootid == 0))

  ## Fit with adjusted model for variable importance
, tar_target(fitted_model_rf_for_VI_files, 
    fit_model_rf(
      best_set.t    = selected_best_rf_for_VI
    , train_data    = splitted_data$outer_train
    , workfl        = NULL
    , purpose       = "VI"
    , model_def     = model_recipe
    , fitting_scale = fitting_scale
    , use_lat_lon   = use_lat_lon
    , hypergrid_id  = hyperparam_grid$grid_id
    , outpath       = "outputs/fitted_models"
    , overwrite     = FALSE)
    , pattern       = map(selected_best_rf_for_VI)
    , error         = "null"
    , format        = "file")

  ## Build a data structure where fitted models are separated by bootstrap
 , tar_target(fitted_models_for_evaluation_by_bootid, {
     tibble(mod_path = fitted_model_rf_files) %>%
     mutate(bootid = str_extract(mod_path, "(?<=bootid-)\\d+(?=-)") %>% as.numeric()) %>%
     left_join(., folded_data_boot %>% dplyr::select(-folded_data)) %>%
     split_tibble(., "bootid")})

  ## Build a data structure where fitted models are separated by bootstrap
 , tar_target(fitted_models_for_prediction_by_bootid, {
     tibble(mod_path = fitted_model_rf_for_prediction_files) %>%
     mutate(bootid = str_extract(mod_path, "(?<=bootid-)\\d+(?=-)") %>% as.numeric()) %>%
     left_join(., folded_data_boot %>% dplyr::select(-folded_data)) %>%
     split_tibble(., "bootid")})

  ## Build a data structure where fitted models are separated by bootstrap
 , tar_target(fitted_models_for_VI_by_bootid        , {
     tibble(mod_path = fitted_model_rf_for_VI_files) %>%
     mutate(bootid = str_extract(mod_path, "(?<=bootid-)\\d+(?=-)") %>% as.numeric()) %>%
     left_join(., folded_data_boot %>% dplyr::select(-folded_data))})

)


#### Make predictions from the fitted models ----------------------------------------
prediction_setup_targets <- tar_plan(
  
  ## Make predictions for the full dataset, but make note if they are test or not
  tar_target(model_preds_evaluation, predict_model(
    fitted_model_tib = fitted_models_for_evaluation_by_bootid
  , predict_data     = model_data_updated)
  , pattern          = map(fitted_models_for_evaluation_by_bootid))
  
  ## Break up for dynamic branching
, tar_target(prepared_predictions_evaluation, {
   chunked_preds <- prepare_predictions(preds = model_preds_evaluation, points_per_chunk = 200)
   chunked_preds %>% left_join(best_cdf_param_set) }) 
  
  ## Generate cdfs and pdfs for all data points for all modeling methods
, tar_target(built_cdf_pdf, build_cdf_pdf_wrapper(
    preds             = prepared_predictions_evaluation
  , fitting_scale     = fitting_scale
  , uni_point_id_name = "raw_id_new"
  , debugging         = FALSE)
  , pattern           = map(prepared_predictions_evaluation))

  ## Split by bootid for PIT
, tar_target(built_cdf_pdf_boot, built_cdf_pdf %>% split_tibble(., "bootid"))

  ## Estimates for all training and test data (all empirical data)
, tar_target(distributional_summaries_all, {
   fullout <- calculate_distributional_summaries(
     dat          = model_data_updated
   , preds        = built_cdf_pdf_boot
   , known_cats   = FALSE
   , num_out      = 5
   , clust_number = "optimal")
   fullout %>% dplyr::select(bootid, dist_from_lin, ) }
  , pattern      = map(built_cdf_pdf_boot))

  ## For dynamic branching build small "chunks" of covariates that cover all of Africa
, tar_target(xy_chunked
   , tibble(
      chunk = Africa_covariate_set %>%
        mutate(Species = factor(Species, levels = levels(model_data_updated$Species))) %>%
        mutate(N_as_pred = log(100), Outbreak_Numeric = NA) %>%
        mutate(y = NA, .after = index) %>%
        ## irrelevant because this is just an index column and it means nothing for out of sample predictions
        mutate(chunk_up = floor(index / 2500) + 1, raw_id = 1, .after = index) %>% 
        split_tibble(., "chunk_up") %>% unname()) %>%
        mutate(chunk_id = seq(n())) %>% group_by(chunk_id) %>% tar_group(), iteration = "group")

  ## Estimated groupings for the empirical data, summarized in a few ways
, tar_target(distribution_exploration, explore_estimated_distributions(
    dist_sum = clusters_rf
  , raw_dat  = (partially_cleaned_data %>% filter(dataset == "seroprevalence_data") %>% pull(cleaned_data))[[1]]))

## Reduce the size of the object to just the few fields needed for the finalized choice for model predictions
, tar_target(preds_with_fits_boot, {
  tibble(bootid = names(fitted_models_for_prediction_by_bootid), fitted_models = fitted_models_for_prediction_by_bootid) %>%
    mutate(bootid = as.numeric(bootid)) %>% 
    left_join(., best_cdf_param_set %>% nest(cdf_params = -bootid)) %>%
    group_by(bootid) %>% tar_group()}, iteration = "group")

)

## First option for getting the full-Africa predictions -- do everything in one long step
 ## NOTE !! IMPORTANT !! this option doesn't produce the saved files of the full CDFs, just the summarized versions
prediction_targetsA <- tar_plan(

  ## path to saved predictions
  tar_target(saved_preds_path, "outputs/predictions")

  ## Make predictions for entire map, but do so a chunk at a time and only save the 
   ## summarized output for memory considerations
, tar_target(prepared_predictions_map_files, out_of_data_est_wrapper(
    preds              = preds_with_fits_boot
  , predict_data       = xy_chunked
  , fitting_scale      = fitting_scale
  , outpath            = saved_preds_path
  , overwrite          = FALSE)
  , pattern            = cross(xy_chunked, preds_with_fits_boot)
  , error              = "null"
  , format             = "file")

 ## Load and join all of the saved predictions for making clusters
, tar_target(prepared_predictions_map, {purrr::map(prepared_predictions_map_files, .f = function(x) read.csv(x)) %>% bind_rows()})

)

## Second option for getting the full-Africa predictions -- multiple smaller steps with intermediate output
prediction_targetsA_alt <- tar_plan(
 
  ## Set up an alternative XY grid
  tar_target(xy_chunked_alt, {
    expand.grid(
      chunksval = seq(nrow(xy_chunked))
    , bootsval  = seq(nrow(preds_with_fits_boot_adj))
    ) %>% mutate(index = seq(n()), chunk_up = floor(index / nco) + 1, .after = index) %>% 
      split_tibble(., "chunk_up") %>% unname()
  })
  
, tar_target(raw_predictions, out_of_data_est_wrapper_alt(
    xy_chunked               = xy_chunked_alt
  , preds_with_fits_boot_adj = preds_with_fits_boot_adj
  , overwrite                = FALSE)
  , pattern                  = map(xy_chunked_alt)
  , error                    = "null"
  , format                   = "file")
  
  ## NOTE!! WARNING!! Alt hacky strategy to reference first step fits done elsewhere, load them and do the cdf fitting here
   ## !!! Step out of targets to build the files in "outputs/predictions_raw2" and then step back into targets when they are made
   ## NOTE!! To get these files see scr/preds_sep_fiorst_step.R
, tar_target(raw_files_list, {
    fff <- paste("outputs/predictions_raw", list.files("outputs/predictions_raw"), sep = "/")
    fff2 <- tibble(fpath = fff) %>% 
      rowwise() %>%
      mutate(bootid = strsplit(fpath, "boot_")[[1]][2], chunkid = strsplit(fpath, "chunk_")[[1]][2]) %>%
      mutate(bootid = strsplit(bootid, "_")[[1]][1], chunkid = strsplit(chunkid, ".parquet")[[1]][1]) %>%
      mutate(bootid = as.numeric(bootid), chunkid = as.numeric(chunkid)) %>%
      ungroup() %>%
      left_join(., preds_with_fits_boot_adj %>% dplyr::select(bootid, cdf_params)) %>%
      rowwise() %>%
      tar_group()
    return(fff2)
  }, iteration = "group")
  
  ## Resort how predictions are stored for making CDFs
  , tar_target(raw_files_list_organized, organize_for_CDFs(all_preds = raw_files_list))
  , tar_target(raw_files_list_organized.preds, raw_files_list_organized[[1]])
  , tar_target(raw_files_list_organized.cdfpars, raw_files_list_organized[[2]])
  
  ## cdf fits from these saved raw quantile fits
  , tar_target(cleaned_predictions, predict_model_all_B(
    preds_tib      = raw_files_list_organized.preds
    , cdf_params     = raw_files_list_organized.cdfpars
    , fitting_scale  = "prob"
    , outpath1       = "outputs/predictions_final2/"
    , outpath2       = "outputs/complete_predicted_cdfs/"
    , overwrite      = FALSE)
    , pattern        = map(raw_files_list_organized.preds)
    , error          = "null"
    , format         = "file")
  
  ## prepared_predictions_map from the saved files
  , tar_target(prepared_predictions_map_adj, {
    ppm <- cleaned_predictions
    ppm <- purrr::map(seq_along(ppm), .f = function(z) { read_parquet(ppm[z]) })
    ppm <- bind_rows(ppm)
    ppm <- ppm %>% 
      dplyr::select(bootid, index, contains("cdf")) %>%
      nest(cdf_x = contains("cdf"))
    return(ppm)
  })
   
)

## Get the clusters
prediction_targetsB <- tar_plan(

  ## Summarize CDFs, place pixels into clusters, and determine variation in cluster ID among
   ## bootsraps for a form of uncertainty by pixel
  ## Note: colors and color muting/softening set manually inside of function
  tar_target(predicted_clusters, predict_clusters(
    preds            = prepared_predictions_map
  , dat              = Africa_covariate_set
  , lwr              = "cdf_10"
  , mid              = "cdf_25"
  , upr              = "cdf_50"
  , mid_cutoff_upr   = 0.8
  , mid_cutoff_lwr   = 0.2
  , upr_cutoff       = 0.5
  , high_cert_cutoff = 0.85
  , low_cert_cutoff  = 0.7))

)


#### Model diagnostics --------------------------------------------------------------
diagnosis_targets <- tar_plan(
  
  ## Calculate area of applicability
  tar_target(aoa_envelope, compute_aoa(
     model_fit           = (fitted_models_for_VI_by_bootid %>% filter(grepl("0.5", mod_path)))
   , training_data       = splitted_data$outer_train
   , prediction_data.all = Africa_covariate_set %>% filter(Species == unique(Species)[1])
     ## Being rather conservative here
   , threshold_p         = 0.80))
  
  ## extract out just the raw data boot for PIT
, tar_target(cdfs_for_pit, built_cdf_pdf_boot[1])
  
  ## Calculate PIT from fitted CDFs for test data
, tar_target(pit_outcomes, generate_pit_metric(
    dat         = splitted_data$outer_test
  , preds       = cdfs_for_pit
  , all_dat     = Africa_covariate_set %>% filter(Species == unique(Species)[1]))
  , pattern     = map(cdfs_for_pit))

  ## Calculate variable importance and partial dependence patterns for the top few variables
, tar_target(variable_importance, calculate_variable_importance(
    fitted_model = fitted_models_for_VI_by_bootid
  , dat          = model_data_updated
  , num_vars     = 15) 
  , pattern      = map(fitted_models_for_VI_by_bootid))

  ## Comparison of the shapes of the partial dependence plots between methods and among quantiles
, tar_target(variable_importance_among, compare_vi(variable_importance))

  ## alternative view of predictions with just the main dataset 
, tar_target(prepared_predictions_map_unboot, prepared_predictions_map %>% filter(bootid == 0))

, ## Summarizing case data into H3 hex regions and adding cases for one form of validation
  tar_target(prepped_preds, prep_preds_for_validation(
    predictions   = prepared_predictions_map_adj_unboot
  , covdat        = Africa_covariate_set %>% filter(Species == unique(Species)[1])
  , cases         = (finalized_data %>% filter(dataset == "human_cases") %>% pull(cleaned_data))[[1]]
  , animal_cases  = (finalized_data %>% filter(dataset == "rvf_outbreaks_wahis") %>% pull(raw_data))[[1]]
  , human_sero    = (finalized_data %>% filter(dataset == "seroprevalence_data") %>% pull(raw_data))[[1]] %>% filter(Species == "Human")
  , path_to_hexes = "data/region_hexes.Rds"))

  ## linear models for comparing predicted CDF means to CDF var 
  , tar_target(validation_lms, fit_validation_lms(hexpreds = prepped_preds))

)

#### Plot outputs -----------------------------------------------------------------
plotting_targets <- tar_plan(
  
 ## Series of validation plots
  tar_target(validation_figures, plot_validation(prepped_preds))

 ## And a crosstalk html widget for fun visualizations, somewhat for ease of data
  ## exploration, but mostly for sharing results
, tar_target(crosstalk_figure, create_crosstalk_figure(
    prepped_preds = prepped_preds
  , axis_one      = "cdf_mean"
  , axis_two      = "cdf_80"
  , map_color_var = "cdf_var"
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
  ## Will make this custom for presentations and papers, this is fine for stack of figures for "report"
  , predmap     = predicted_clusters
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
, prediction_setup_targets
, prediction_targetsA
, prediction_targetsA_alt
, prediction_targetsB
, diagnosis_targets
, plotting_targets
, write_targets
)
