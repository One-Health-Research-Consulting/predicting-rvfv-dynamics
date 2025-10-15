#' Extract the best hyperparameter set and fit the model with this hyperparameter set
#' to the entire training dataset
#'
#'
#' @title fit_model

#' @param best_set.t Best hyperparameter set for each quantile for a given method with workflows
#' @param train_data The entire training dataset
#' @param purpose Either "VI" or "prediction"
#' @return Tibble of fitted model and variable importance
#' @author Morgan Kain
#' @export

fit_model_rf   <- function(best_set.t, train_data, purpose) {
  
  ## Use the workflow that allows for either variable importance calculation or prediction
  if (purpose == "VI") {
    workflow.t <- best_set.t$adj_workflow[[1]]
  } else if (purpose == "prediction") {
    workflow.t <- best_set.t$workflow[[1]]
  } else {
    stop("Choose either VI or prediction for purpose")
  }
  
  best_pars.t    <- best_set.t$params[[1]]

  ## Update the workflow with the best set of hyperparameters
  model <- workflow.t %>% 
    extract_spec_parsnip() %>% 
    finalize_model(best_pars.t)
  
  workflow.t %<>% update_model(model)

  ## Use the entire training dataset to fit the model before testing on holdout data
  final_rf_fit <- workflow.t %>% fit(data = train_data)
  
  ## Extract model fit out of the parsnip ecosystem for making predictions
  rf_extracted_fit <- extract_fit_parsnip(final_rf_fit)
  
  ## Extract Variable Importance
  vi_rf  <- enframe(rf_extracted_fit$fit$variable.importance, name = "variable", value = "importance")
  
  return(
    tibble(
      full_fitted_workflow = final_rf_fit %>% list()
    , fitted_model         = rf_extracted_fit %>% list()
    , variable_import      = vi_rf %>% list()
    )
  )
  
}

fit_model_gbm <- function(best_set.t, train_data) {
  
  workflow.t    <- best_set.t$workflow[[1]]
  quantile.t    <- best_set.t$quantile
  best_pars.t   <- best_set.t$params[[1]]
  quantile_name <- paste("Q", paste(quantile.t*100, "%", sep = ""), sep = "")
  
  ## Update the workflow object with the best set of hyperparameters
  model <- workflow.t %>% 
    extract_spec_parsnip() %>% 
    finalize_model(best_pars.t)
  
  workflow.t %<>% update_model(model)
  
  ## Use the entire training dataset to fit the model before testing on holdout data
  final_gbm_fit     <- workflow.t %>% fit(data = train_data)
  
  ## Extract model fit out of the parsnip ecosystem for making predictions
  gbm_extracted_fit <- extract_fit_parsnip(final_gbm_fit)
  
  ## Extract variable importance
  vi_gbm <- lgb.importance(gbm_extracted_fit$fit)
  
  return(
    tibble(
      full_fitted_workflow = final_gbm_fit %>% list()
    , fitted_model         = gbm_extracted_fit %>% list()
    , variable_import      = vi_gbm %>% list()
    )
  )
  
}

