################################################################################
### Project build script                                                     ###
### Main script for code associated with the publication                     ###
### "Beyond Epidemic and Inter-Epidemic: Predicting the Rift Valley Fever    ###
###    Virus Transmission Spectrum Across Africa"                            ###
################################################################################

#### Notes ---------------------------------------------------------------------------

## 1) For further description about each target see docs/REMIT_Code_Walkthrough.docx

## 2) Some older commits that are not relevant to the publication but may be of interest:
 ## A) Simulation data and model dev on simulated data see commit prior to October 7, 2025
 ## B) For early development (multi-method fits including LightGBM) see commit prior to December 8, 2025

## 4) Due to a series of issues in using tune::tune_grid() and the custom pinball metric,
 ## the tidymodels ecosystem is used, but not entirely. Many of the targets and 
 ## dynamic branching used in this workflow steps outside of canned tidymodels


#### Setup  -----------------------------------------------------------------------

suppressPackageStartupMessages(source("packages.R"))
for (f in list.files(here::here("R"), full.names = TRUE)) source(f)
source("_targets_settings.R")
set.seed(10001)

## if TRUE, use a small set of covariates for pipeline work
 ## if FALSE, use a large set of covariates for fitting / analysis
fitting_debug <- FALSE


#### Data input -------------------------------------------------------------------
data_input_targets <- tar_plan(

  ## Very first step is to create all needed directories if they do not yet exist
   ## (Some are in .gitignore so won't show up when repo pulled)
  tar_target(made_directories, make_directories(
     needed_directories <- c("outputs/"
      , "outputs/coarse_grid_tuning"
      , "outputs/fine_grid_tuning"
      , "outputs/fitted_models"
      , "outputs/predictions_for_cdfs"
      , "outputs/predictions_raw"
      , "outputs/predictions_final"
      , "outputs/complete_predicted_cdfs")))

  ## Needed data sources
, tar_target(data_sources, c(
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

  ## Fitting focus -- "Human" or "non-human". For the manuscript only "non-human"
   ## is relevant
, tar_target(fitting_focus, "non-human")

  ## Scale to fit on ('logit' or 'prob')
, tar_target(fitting_scale, "prob")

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
, tar_target(path_to_cov_info, if (fitting_debug) {
    "data/covs_to_keep_debug.csv"
    } else {
    "data/covs_to_keep_all.csv"
    })

)

#### Data processing --------------------------------------------------------------
data_processing_targets <- tar_plan(

  ## Intermediate step of joined / cleaned seroprevalence and case data
  tar_target(partially_cleaned_data, clean_data(
    raw_data       = imported_data
  , squeeze_prior  = squeezing_prior
  , africa_regions = africa_regions
  , fitting_scale   = fitting_scale
  , fitting_focus   = fitting_focus))

  ## Summarize covariate data spatially for the scale of all seroprevalence data
, tar_target(finalized_data, finalize_data(
    all_dat          = partially_cleaned_data
  , spat_dat         = prepared_covariates
  , spatial_distance = spatial_distance
  , covs_to_keep     = path_to_cov_info))

  ## Extract data for model fitting
, tar_target(model_data, {
    a <- finalized_data |>
    filter(dataset == "seroprevalence_data") |>
    dplyr::select(cleaned_data) |>
    unnest(cleaned_data) |>
    mutate(case_wt = frequency_weights(N), .before = N) |>
    rename(lon = Longitude, lat = Latitude)
    tibble(data_for_fitting = a |> list())})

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
    tdat_for_gg <- rbind(
      splitted_data$outer_train |> mutate(type = "training")
    , splitted_data$outer_test |> mutate(type = "testing"))

      ggplot(tdat_for_gg, aes(lon, lat)) +
       geom_point(aes(colour = type)) +
       scale_colour_brewer(palette = "Dark2")
  })

  ## Build full Africa covaraite set for prediction
, tar_target(Africa_covariate_set, build_full_prediction_set(
    dat          = prepared_covariates
  , model_dat    = model_data$data_for_fitting[[1]]
  , species_list = unique(model_data$data_for_fitting[[1]]$Species) |> as.character()
  , species      = fitting_focus
  , covs_to_keep = path_to_cov_info))

  ## Join data for fitting and testing for downstream pipeline steps
, tar_target(model_data_updated,
             rbind(
               splitted_data$outer_train |>
                 mutate(data_type = "training", .before = 1)
             , splitted_data$outer_test  |>
                 mutate(data_type = "test", .before = 1)
             ) |>
               relocate(lon, lat, .after = data_type) |>
               mutate(point_id = seq_len(n()), .before = 1))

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
    splitted_data$outer_train |>
    ## NOTE: From here on out "point_id" references the training data in sequence
     ## While "raw_id" references the complete dataset before the test data was removed
     ## For the most part, I attempted to us "raw_id" throughout as the identifying column to link things,
     ## though point_id may have trickled through in places
    mutate(point_id = seq_len(n())) |>
    left_join(purrr::pmap(list(folded_data$rset$splits, folded_data$rset$id)
                             , .f = function(x, y) {
                                 tibble(fold_id = y, point_id = x$out_id)
                                }) |>
                bind_rows()) |>
                filter(!is.na(fold_id))})

  ## Take a look at the spatial partitioning of the training folds
, tar_target(check_folded_data, {
     ggplot(train_data_with_fold_id, aes(lon, lat)) + geom_point(aes(colour = fold_id))
    })

  ## Extract the assigned block for each data point, then bootstrap the data and finally
   ## recreate the folds
, tar_target(folded_data_boot, bootstrap_data(
    dat      = train_data_with_fold_id
  , num_boot = 100))

  ## And folds completely unpacked across bootstraps for parallel processing
, tar_target(folded_data_boot_unpacked, folded_data_boot |> dplyr::select(-raw_ids) |> unnest(folded_data))

  ## Create model "recipe"
, tar_target(model_recipe, build_model_recipe(
    dat          = splitted_data
  , fitting_focus = fitting_focus
  , use_lat_lon  = use_lat_lon))

  ## Build the hyperparameter grid
, tar_target(hyperparam_grid, build_hyperparameter_grid(
    rf_tune_pars = rf_tune_pars
  , grid_path    = "data/hypergrid"
  , overwrite    = FALSE
  , seed         = 78261782))

  ## Prep work to build the structures needed for parameter tuning
, tar_target(prepared_tuning, prepare_for_tuning(
    all_quantiles = target_quantiles
  , model_def     = model_recipe
  , hypergrid     = hyperparam_grid$rf_grid[[1]]))

  ## Split up for better parallel processing
, tar_target(prepped_workflow_only, prepared_tuning |> dplyr::select(-tune_grid))

  ## Split up for better parallel processing
, tar_target(hyper_grid, prepared_tuning$tune_grid[[1]] |>
               mutate(index = seq_len(n()), chunk_up = floor(index / 10) + 1) |>
               split_tibble("chunk_up"))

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
  , fitting_focus = fitting_focus
  , outpath       = "outputs/coarse_grid_tuning"
  , overwrite     = FALSE)
  , pattern       = cross(folded_data_boot_unpacked, hyper_grid)
  , error         = "null"
  , format        = "file")

  ## Join all of the saved tuned_model_rf_files Rds files
, tar_target(tuned_model_rf, {
     purrr::map(
       #tuned_model_rf_files
       paste0("outputs/coarse_grid_tuning/", list.files("outputs/coarse_grid_tuning"))
    , .f = function(x) {
      readRDS(x)
     }) |> bind_rows()
   })

  ## Second stage of tuning: fine grid for RF around the best set *for each quantile* found in the
   ## coarse grid search. In the coarse grid search we extract all quantiles for each fit over the
   ## same hyperparameter grid. However, now at this point we hone into the unique hyperparameter
   ## set *for each quantile* to optimize fitting for each individual quantile so that we can get the
   ## best overall fitted cdf
, tar_target(second_grid_rf, build_fine_grid(
    coarse_tune = tuned_model_rf
  , grid_size   = 20) |>
    rowwise() |>
    mutate(sample.fraction = min(sample.fraction, 0.98)) |>
    ungroup() |>
    nest(tune_grid = -bootid))

  ## folded data and tuning grid for fine tuning
, tar_target(folded_data_boot_for_fine, {
    folded_data_boot |> left_join(second_grid_rf) |> unnest(folded_data)
  })

  ## Tuning for fine grid
, tar_target(tuned_model_rf_fine_files, custom_alt_tune_grid(
    tuning.t      = prepped_workflow_only |> dplyr::select(-quantile)
  , folds.t       = folded_data_boot_for_fine
  , grid.t        = NULL
  , round         = "fine"
  , fitting_scale = fitting_scale
  , use_lat_lon   = use_lat_lon
  , lambdas       = NULL
  , hypergrid_id  = hyperparam_grid$grid_id
  , fitting_focus = fitting_focus
  , outpath       = "outputs/fine_grid_tuning"
  , overwrite     = FALSE)
  , pattern       = map(folded_data_boot_for_fine)
  , error         = "null"
  , format        = "file")

  ## Join all of the saved tuned_model_rf_fine_files Rds files
, tar_target(tuned_model_rf_fine, {
     purrr::map(tuned_model_rf_fine_files, .f = function(x) {
         readRDS(x)
      }) |> bind_rows()
    })

  ## Now that we have tuned our model we can bring all of this back together and
   ## identify the best set of hyperparameters for each method. Once done, we can
   ## then send this set of parameters in to the function following to update the
   ## workflow with that set of hyperparamters to use to fit the entire training
   ## set with no withheld data
, tar_target(selected_best_rf, {
   best.t <- select_best(loss_measures = tuned_model_rf)
   best.t |> left_join(folded_data_boot |> dplyr::select(-folded_data)) })

  ## Of all tuning with all lambda, just extract out lambda_selected
, tar_target(best_for_prediction, selected_best_rf |> filter(lambda == lambda_selected))

  ## Parameter set for CDF calibration
, tar_target(cdf_parameters, expand.grid(
    ## Work suggests that FALSE here is strictly worse so dropping it from the options
     ## to save computation time
    smooth_zeros      = TRUE
  , smoothness_adjust = seq(1.5, 2.5, by = 0.5)
  , start_k           = seq(7, 11, by = 2)
  , sero_at_zero      = c(0.0001, 0.00001, 0.000001, 0.0000001)
  , second_sero       = seq(0.002, 0.006, by = 0.001)) |>
    filter(!(smooth_zeros == FALSE & smoothness_adjust > 1)) |>
    as.data.frame() |>
    mutate(index = seq_len(n())) |>
    mutate(chunk_up = floor(index / 30) + 1) |>
    split_tibble("chunk_up") |>
    unname())

  ## folded data and tuning grid for fine tuning
, tar_target(folded_data_boot_for_preds, {
    folded_data_boot_unpacked |>
    left_join(best_for_prediction |> dplyr::select(-raw_ids) |> nest(pars = -bootid)) })

  ## Predictions per fold to be the predictions for the CDF calibration
, tar_target(fold_level_predictions, generate_fold_level_predictions(
    folds.t       = folded_data_boot_for_preds
  , workfl        = prepped_workflow_only$workflow
  , use_lat_lon   = use_lat_lon
  , fitting_scale = fitting_scale
  , outpath       = "outputs/predictions_for_cdfs"
  , overwrite     = FALSE)
  , pattern       = map(folded_data_boot_for_preds)
  , format        = "file")

  ## Further data structure building for parallel processing
, tar_target(fold_level_predictions_for_parallel, {
  
    ttt <- purrr::map(fold_level_predictions, .f = function(x) {
      read_parquet(x)
    })
  
    ttt |>
    bind_rows() |>
    group_by(raw_id, Quantile) |>
    mutate(raw_id_seq = seq_len(n())) |>
    rowwise() |>
    mutate(raw_id_new = paste(raw_id, raw_id_seq, sep = "-"), .after = raw_id) |>
    ungroup() |>
    dplyr::select(-raw_id_seq) |>
    split_tibble("bootid") })

  ## Do the cdf construction and PIT calculation for CDF calibration
, tar_target(calibrated_cdf_parameters, calibrate_cdf_parameters(
    preds             = fold_level_predictions_for_parallel
  , cdf_params        = cdf_parameters
  , fitting_scale     = fitting_scale
  , nbins             = 30
  , uni_point_id_name = "raw_id_new"
  , outpath           = "outputs/cdf_parameters"
  , overwrite         = FALSE)
  , pattern           = cross(fold_level_predictions_for_parallel, cdf_parameters))

  ## Determine the best set of tuning knobs for cdf fitting
, tar_target(best_cdf_param_set, {
  
    cp <- purrr::map(calibrated_cdf_parameters, .f = function(x) {
      read_parquet(x)
    }) |> bind_rows()
  
    cp |>
    group_by(bootid, method, penalty) |>
    arrange(loss) |>
    mutate(ord = seq_len(n())) |>
    group_by(bootid, smooth_zeros, smoothness_adjust, start_k, sero_at_zero, second_sero) |>
    summarize(mean_ord = mean(ord)) |>
    arrange(mean_ord) |>
    group_by(bootid) |>
    dplyr::slice(1) |>
    dplyr::select(-mean_ord)
    
  })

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
    , fitting_focus = fitting_focus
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
    , fitting_focus = fitting_focus
    , outpath       = "outputs/fitted_models"
    , overwrite     = FALSE)
    , pattern       = map(best_for_prediction)
    , error         = "null"
    , format        = "file")

  ## Extract out just the model fitted to the main dataset for VI, not all bootstraps
, tar_target(selected_best_rf_for_VI, selected_best_rf |> filter(bootid == 0))

  ## Fit with adjusted model for variable importance for just main data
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
    , fitting_focus = fitting_focus
    , outpath       = "outputs/fitted_models"
    , overwrite     = FALSE)
    , pattern       = map(selected_best_rf_for_VI)
    , error         = "null"
    , format        = "file")

  ## Build a data structure where fitted models are separated by bootstrap
, tar_target(fitted_models_for_evaluation_by_bootid, {
     tibble(mod_path = fitted_model_rf_files) |>
     mutate(bootid = str_extract(mod_path, "(?<=bootid-)\\d+(?=-)") |>
      as.numeric()
     ) |>
     left_join(
        folded_data_boot |>
        dplyr::select(-folded_data)
     ) |>
     split_tibble("bootid")})

  ## Build a data structure where fitted models are separated by bootstrap
, tar_target(fitted_models_for_prediction_by_bootid, {
     tibble(mod_path = fitted_model_rf_for_prediction_files) |>
     mutate(bootid = str_extract(mod_path, "(?<=bootid-)\\d+(?=-)") |>
       as.numeric()
     ) |>
     left_join(
        folded_data_boot |>
        dplyr::select(-folded_data)) |>
     split_tibble("bootid")})

  ## Build the needed data structure (but don't need to split by bootid for VI
   ## becuase use bootid == 0)
, tar_target(fitted_models_for_VI, {
     tibble(mod_path = fitted_model_rf_for_VI_files) |>
     mutate(bootid = str_extract(mod_path, "(?<=bootid-)\\d+(?=-)") |>
       as.numeric()
     ) |>
     left_join(folded_data_boot |> dplyr::select(-folded_data))
     })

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
   chunked_preds |> left_join(best_cdf_param_set) })

  ## Generate cdfs and pdfs for all data points for all modeling methods
, tar_target(built_cdf_pdf, build_cdf_pdf_wrapper(
    preds             = prepared_predictions_evaluation
  , fitting_scale     = fitting_scale
  , uni_point_id_name = "raw_id_new"
  , debugging         = FALSE)
  , pattern           = map(prepared_predictions_evaluation))

  ## Split by bootid for PIT
, tar_target(built_cdf_pdf_boot, built_cdf_pdf |> split_tibble("bootid"))

  ## Estimates for all training and test data (all empirical data)
, tar_target(distributional_summaries_all, calculate_distributional_summaries(
     dat          = model_data_updated
   , preds        = built_cdf_pdf_boot
   , known_cats   = FALSE
   , num_out      = 5
   , clust_number = "optimal")
   , pattern      = map(built_cdf_pdf_boot))

  ## For dynamic branching build small "chunks" of covariates that cover all of Africa
, tar_target(xy_chunked
   , tibble(
      chunk = Africa_covariate_set |>
        mutate(Species = factor(Species, levels = levels(model_data_updated$Species))) |>
        ## Mean in dataset
        mutate(N_as_pred = log(71), Outbreak_Numeric = NA) |>
        mutate(y = NA, .after = index) |>
        ## irrelevant because this is just an index column and it means nothing for out of sample predictions
        mutate(chunk_up = floor(index / 2500) + 1, raw_id = 1, .after = index) |>
        split_tibble("chunk_up") |>
          unname()) |>
        mutate(chunk_id = seq_len(n())) |>
        group_by(chunk_id) |>
        tar_group()
      , iteration = "group")

  ## Reduce the size of the object to just the few fields needed for the finalized choice for model predictions
, tar_target(preds_with_fits_boot, {
   tibble(bootid = names(fitted_models_for_prediction_by_bootid), fitted_models = fitted_models_for_prediction_by_bootid) |>
    mutate(bootid = as.numeric(bootid)) |>
    left_join(best_cdf_param_set |>
      nest(cdf_params = -bootid)
     ) |>
    group_by(bootid) |>
    tar_group()
    }
    , iteration = "group")

)

##### Get the full-Africa predictions using two smaller steps with intermediate output ----------------------
prediction_targets <- tar_plan(

  ## Set up a master boot by xy_chunk id lookup to send jobs to workers for making the quantile
   ## predictions from the fitted models
  tar_target(xy_chunked_alt, {
    tibble(bootid = unique(preds_with_fits_boot$bootid)) |>
      cross_join(tibble(chunksval = seq_len(nrow(xy_chunked)))) |>
      rowwise() |>
      tar_group()
      }
      , iteration = "group")

  ## make the predictions and save parquet files
, tar_target(raw_predictions, out_of_data_est_wrapper(
    xy_piece      = xy_chunked_alt
  , xy_chunked    = xy_chunked
  , mod_preds     = preds_with_fits_boot
  , fitting_focus = fitting_focus
  , outpath       = "outputs/predictions_raw/"
  , overwrite     = FALSE)
  , pattern       = map(xy_chunked_alt)
  , error         = "null"
  , format        = "file")

  ## link the saved parquet files of the saved fits to id columns and cdf_parameters for fitting cdfs
, tar_target(raw_files_list, {
    tibble(fpath = raw_predictions) |>
      rowwise() |>
      mutate(bootid = strsplit(fpath, "boot_")[[1]][2], chunkid = strsplit(fpath, "chunk_")[[1]][2]) |>
      mutate(bootid = strsplit(bootid, "_")[[1]][1], chunkid = strsplit(chunkid, ".parquet")[[1]][1]) |>
      mutate(Species = strsplit(chunkid, "_")[[1]][2], chunkid = strsplit(chunkid, "_")[[1]][1]) |>
      mutate(bootid = as.numeric(bootid), chunkid = as.numeric(chunkid)) |>
      ungroup() |>
      left_join(
        preds_with_fits_boot |>
        dplyr::select(bootid, cdf_params)
      ) |>
      rowwise() |>
      tar_group()
      }
      , iteration = "group")

  ## Resort how predictions are stored for making CDFs
, tar_target(raw_files_list_organized, organize_for_CDFs(all_preds = raw_files_list, chunklength = 25))
, tar_target(raw_files_list_organized.preds, raw_files_list_organized[[1]])
, tar_target(raw_files_list_organized.cdfpars, raw_files_list_organized[[2]])

  ## some paths
, tar_target(predictions_outpath, "outputs/predictions_final/")
, tar_target(cdfs_outpath, "outputs/complete_predicted_cdfs/")

  ## cdf fits from these saved raw quantile fits
, tar_target(cleaned_predictions, predict_model_all_B(
    preds_tib     = raw_files_list_organized.preds
  , cdf_params    = raw_files_list_organized.cdfpars
  , fitting_scale = "prob"
  , outpath1      = predictions_outpath
  , outpath2      = cdfs_outpath
  , fitting_focus = fitting_focus
  , overwrite     = FALSE)
  , pattern       = map(raw_files_list_organized.preds)
  , error         = "null"
  , format        = "file")

  ## Create the tibble for making clusters from the saved files of the CDFs
, tar_target(prepared_predictions_map, {
    cp <- cleaned_predictions[grepl(predictions_outpath, cleaned_predictions)]
    purrr::map(seq_along(cp), .f = function(z) {
      read_parquet(cp[z]) |>
      dplyr::select(bootid, index, contains("cdf"), dist_from_lin_ord_mean, dist_from_lin_ord_max) |>
      nest(cdf_x = contains("cdf"))
   }) |>
   bind_rows()
   })

  ## Organize the full CDFs into an array for map visual
, tar_target(full_CDF_array, {
    cp        <- cleaned_predictions[grepl(cdfs_outpath, cleaned_predictions)]
    finer_grid <- seq(0, 1, by = 0.01)
    purrr::map(seq_along(cp), .f = function(z) {
      read_parquet(cp[z]) |>
        mutate(Prediction = round(Prediction, 3)) |>
        filter(Prediction %in% finer_grid)
    }) |>
    bind_rows()
    })

  ## Extract out just the main fit
, tar_target(CDF_just_main_fit, full_CDF_array[, 1:3])

  ## NOTE: Open and edit function to change cutoff values
, tar_target(cutoff_tibbles, build_cutoff_tibbles(fitting_focus))

  ## Do clustering based on the full CDFs for more complete customization
, tar_target(predicted_clusters, predict_clusters(
    preds         = full_CDF_array
  , dat           = Africa_covariate_set
  , cutoff_tibble = cutoff_tibbles
  , color_vec     = c("#2266A0", "#85C1D8", "#DCDCDC", "#A82E2E", "#C77979")))

## Clustering across a wide array of cutoff values for a visualization app
, tar_target(cutoff_options, {
    cuts <- build_cutoff_grid(100)
    write.csv(cuts, "shiny/cutoff_grid.csv")
    cuts })

, tar_target(predicted_clusters_for_app, predict_clusters_with_cutoff_variety(
    preds         = CDF_just_main_fit
  , dat           = Africa_covariate_set
  , cutoff_tibble = cutoff_options
  , save_path     = "shiny/"
  , overwrite     = TRUE)
  , pattern       = map(cutoff_options)
  , error         = "null"
  , format        = "file")

)

#### Model diagnostics --------------------------------------------------------------
diagnosis_targets <- tar_plan(

  ## Calculate area of applicability
  tar_target(aoa_envelope, compute_aoa(
     model_fit            = (fitted_models_for_VI |> filter(grepl("0.5", mod_path)))
   , training_data       = splitted_data$outer_train
   , prediction_data.all = Africa_covariate_set |> filter(Species == unique(Species)[1])
     ## Being rather conservative here
   , threshold_p         = 0.80))

  ## extract out just the raw data boot for PIT
, tar_target(cdfs_for_pit, built_cdf_pdf_boot[1])

  ## Calculate PIT from fitted CDFs for test data
, tar_target(pit_outcomes, generate_pit_metric(
    dat     = splitted_data$outer_test
  , preds   = cdfs_for_pit
  , all_dat = Africa_covariate_set |> filter(Species == unique(Species)[1]))
  , pattern = map(cdfs_for_pit))

  ## Calculate variable importance and partial dependence patterns for the top few variables
, tar_target(variable_importance, calculate_variable_importance(
    fitted_model = fitted_models_for_VI
  , dat         = model_data_updated
  , num_vars    = 15)
  , pattern     = map(fitted_models_for_VI))

  ## Comparison of the shapes of the partial dependence plots between methods and among quantiles
, tar_target(variable_importance_among, compare_vi(variable_importance))

  ## alternative view of predictions with just the main dataset
, tar_target(prepared_predictions_map_unboot, prepared_predictions_map |> filter(bootid == 0))

  ## Summarizing case data into H3 hex regions and adding cases for one form of validation
, tar_target(prepped_preds, prep_preds_for_validation(
    predictions   = prepared_predictions_map_unboot
  , covdat        = Africa_covariate_set |> filter(Species == unique(Species)[1])
  , cases         = (finalized_data |> filter(dataset == "human_cases") |> pull(cleaned_data))[[1]]
  , animal_cases  = (finalized_data |> filter(dataset == "rvf_outbreaks_wahis") |> pull(raw_data))[[1]]
  , human_sero    = (finalized_data |> filter(dataset == "seroprevalence_data") |> pull(raw_data))[[1]] |> filter(Species == "Human")
  , path_to_hexes = "data/region_hexes.Rds"))

  ## linear models for comparing predicted CDF means to CDF var
, tar_target(validation_lms, fit_validation_lms(hexpreds = prepped_preds))

)

#### Plot outputs -----------------------------------------------------------------
plotting_targets <- tar_plan(

 ## Series of validation plots
  tar_target(validation_figures, plot_validation(prepped_preds))

 ## Build and save the components for the html interactive map
, tar_target(built_app_components, build_app_components(
    mapdat        = prepared_predictions_map
  , clusts        = predicted_clusters
  , allcdfs       = full_CDF_array
  , allpixels     = Africa_covariate_set
  , regions       = africa_regions
  , fitting_focus = fitting_focus
  , overwrite     = FALSE)
  , error         = "null"
  , format        = "file")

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
, prediction_targets
, diagnosis_targets
, plotting_targets
, write_targets
)
