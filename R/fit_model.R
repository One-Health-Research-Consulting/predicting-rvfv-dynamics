#' Extract the best hyperparameter set and fit the model with this hyperparameter set
#' to the entire training dataset
#'
#'
#' @title fit_model

#' @param best_set.t Best hyperparameter set for each quantile for a given method with workflows
#' @param train_data The entire training dataset
#' @param workfl workflow for this model
#' @param purpose Either "VI" or "prediction" or "evaluation"
#' @param model_def model definition if needed (only for VI)
#' @return Tibble of fitted model and variable importance
#' @author Morgan Kain
#' @export

fit_model_rf   <- function(best_set.t, train_data, workfl, purpose, model_def
                           , fitting_scale, use_lat_lon, hypergrid_id, fitting_focus
                           , outpath, overwrite) {

  ## Set filenames
  save_filename <- paste(
      outpath
    , "/"
    , purpose
    , "_"
    , paste("bootid", best_set.t$bootid, sep = "-")
    , "-"
    , best_set.t$quantile
    , "_"
    , best_set.t$lambda
    , "_"
    , fitting_focus
    , "_"
    , fitting_scale
    , "_"
    , use_lat_lon
    , "_"
    , hypergrid_id
    , ".Rds"
    , sep = "")

  ## Check if saved file exists and not overwrite
  if (file.exists(save_filename) && !overwrite) {
    test_load <- try({
        readRDS(save_filename)
    }, silent = TRUE)
    if (class(test_load)[1] != "try-error") {
      message("file already exists and can be loaded, skipping processing")
      return(save_filename)
    }
  }

  ## Build the correct data structure for this bootstrap
  train_data.boot <- data.frame(raw_id = best_set.t$raw_ids[[1]]) |>
    left_join(train_data)

  if (purpose == "VI") {
    ## Build the adjusted workflow for VI
    workflow.t  <- rf_workflow_for_vi(model_def = model_def, best_set = best_set.t$params[[1]])$adj_wf[[1]]
  } else {
    workflow.t  <- workfl[[1]]
  }

  best_pars.t <- best_set.t$params[[1]]

  ## Update the workflow with the best set of hyperparameters
  model <- workflow.t |>
    extract_spec_parsnip() |>
    finalize_model(best_pars.t)

  workflow.t <- workflow.t |> update_model(model)

  ## if purpose is for out of sample prediction
  if (purpose == "prediction") {
    rec        <- workflows::extract_preprocessor(workflow.t)
    rec_new    <- rec |> update_role(Outbreak_Numeric, new_role = "id")
    workflow.t  <- workflow.t |> workflows::update_recipe(rec_new)
    train_data <- train_data |> mutate(block_id = as.integer(1))
  }

  succ_save <- FALSE

  while (!succ_save) {

  ## Use the entire training dataset to fit the model before testing on holdout data
  final_rf_fit <- workflow.t |> fit(data = train_data.boot)

  ## Extract model fit out of the parsnip ecosystem for making predictions
  rf_extracted_fit <- extract_fit_parsnip(final_rf_fit)

  ## Extract Variable Importance
  if (purpose == "VI") {
    vi_rf  <- enframe(rf_extracted_fit$fit$variable.importance, name = "variable", value = "importance")
  } else {
    vi_rf <- NA
  }

  fitted_out <- best_set.t |>
    bind_cols(
    tibble(
      full_fitted_workflow = final_rf_fit |> list()
    , fitted_model        = rf_extracted_fit |> list()
    , variable_import    = vi_rf |> list()
  ))


  ## Quite a few issues with saving sometimes for unknown reasons so jump through
   ## some hoops to get a successful saved file
  saveRDS(fitted_out, save_filename)

  test_read <- try({
    readRDS(save_filename)
  }, silent = TRUE)

  if (class(test_read)[1] == "try-error") {
    saveRDS(fitted_out, save_filename)
  } else {
    succ_save <- TRUE
    return(save_filename)
  }

  test_read <- try({
    readRDS(save_filename)
  }, silent = TRUE)

  if (class(test_read)[1] == "try-error") {
    ## Try the fit and then saving again
    succ_save <- FALSE
  } else {
    return(save_filename)
  }

  }

}
