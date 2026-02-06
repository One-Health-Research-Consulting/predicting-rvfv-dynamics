#' Extract the best hyperparameter set and fit the model with this hyperparameter set
#' to the entire training dataset
#'
#'
#' @title fit_model

#' @param best_set.t Best hyperparameter set for each quantile for a given method with workflows
#' @param train_data The entire training dataset
#' @param workfl workflow for this model
#' @param purpose Either "VI" or "prediction" or "evaluation"
#' @return Tibble of fitted model and variable importance
#' @author Morgan Kain
#' @export

fit_model_rf   <- function(best_set.t, train_data, workfl, purpose
                           , fitting_scale, use_lat_lon, hypergrid_id, outpath, overwrite) {
  
  ## Set filenames
  save_filename <- paste(
      outpath
    , "/"
    , purpose
    , "_"
    , best_set.t$quantile
    , "_"
    , best_set.t$lambda
    , "_"
    , fitting_scale
    , "_"
    , use_lat_lon
    , "_"
    , hypergrid_id
    , ".Rds"
    , sep = "")
  
  ## Check if saved file exists and not overwrite
  if (file.exists(save_filename) & !overwrite) {
    message("file already exists and can be loaded, skipping processing")
    return(save_filename)
  }
  
  if (purpose == "VI") {
    workflow.t  <- best_set.t$adj_wf[[1]]
    best_pars.t <- best_set.t$best_set[[1]]
  } else {
    workflow.t  <- workfl[[1]]
    best_pars.t <- best_set.t$params[[1]]
  }
  
  ## Update the workflow with the best set of hyperparameters
  model <- workflow.t %>% 
    extract_spec_parsnip() %>% 
    finalize_model(best_pars.t)
  
  workflow.t %<>% update_model(model)
  
  ## if purpose is for out of sample prediction
  if (purpose == "prediction") {
    rec        <- workflows::extract_preprocessor(workflow.t)
    rec_new    <- rec %>% update_role(Outbreak_Numeric, new_role = "id")
    workflow.t %<>% workflows::update_recipe(rec_new)
    train_data %<>% mutate(block_id = as.integer(1))
  }
  
  ## Use the entire training dataset to fit the model before testing on holdout data
  final_rf_fit <- workflow.t %>% fit(data = train_data)
  
  ## Extract model fit out of the parsnip ecosystem for making predictions
  rf_extracted_fit <- extract_fit_parsnip(final_rf_fit)
  
  ## Extract Variable Importance
  if (purpose == "VI") {
    vi_rf  <- enframe(rf_extracted_fit$fit$variable.importance, name = "variable", value = "importance")
  } else {
    vi_rf <- NA
  }
  
  fitted_out <- best_set.t %>% 
    bind_cols(
    .
  , tibble(
      full_fitted_workflow = final_rf_fit %>% list()
    , fitted_model         = rf_extracted_fit %>% list()
    , variable_import      = vi_rf %>% list()
  ))
  
  saveRDS(fitted_out, save_filename)
  
  return(save_filename)
  
}
