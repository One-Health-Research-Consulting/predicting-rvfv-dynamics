#' Extract the best hyperparameter set and fit the model with this hyperparameter set
#' to the entire training dataset
#'
#'
#' @title fit_model

#' @param best_set.t Best hyperparameter set for each quantile for a given method with workflows
#' @param train_data The entire training dataset
#' @param test_data The entire test dataset
#' @return Tibble of predictions for each holdout data point across all quantiles
#' @author Morgan Kain
#' @export

fit_model_rf <- function(best_set.t, train_data, test_data) {
  
  workflow.t    <- best_set.t$workflow[[1]]
  quantile.t    <- best_set.t$quantile
  best_pars.t   <- best_set.t$pars[[1]]
  quantile_name <- paste("Q", paste(quantile.t*100, "%", sep = ""), sep = "")

  ## Update the workflow object with the best set of hyperparameters
  model <- workflow.t %>% 
    extract_spec_parsnip() %>% 
    finalize_model(best_pars.t)
  
  workflow.t %<>% update_model(model)

  ## Use the entire training dataset to fit the model before testing on holdout data
  final_rf_fit     <- workflow.t %>% fit(data = train_data)
  
  ## Extract model fit out of the parsnip ecosystem for making predictions
  rf_extracted_fit <- extract_fit_parsnip(final_rf_fit)
  
  ## Extract Variable Importance
  vi_rf  <- enframe(rf_extracted_fit$fit$variable.importance, name = "variable", value = "importance")
  
  preds_rf_test <- predict(
    rf_extracted_fit$fit
    , data      = test_data
    , type      = "quantiles"
    , quantiles = quantile.t
    )
  
  pred_tibble_rf        <- as_tibble(preds_rf_test$predictions)
  names(pred_tibble_rf) <- quantile_name
  
  rf_pred <- pred_tibble_rf %>% 
    mutate(Method = "rf") %>% 
    cbind(., test_data %>% dplyr::select(y, weights)) %>%
    left_join(., test_data) %>% 
    mutate(
      Seroprevalence = plogis(y)
      , true_U       = ifelse(Seroprevalence > quantile(Seroprevalence, quantile.t), 1, 0) %>% as.factor()
    ) %>% pivot_longer(
      -c(Method, weights, x1, x2, x3, y, Seroprevalence, true_U) 
      , names_to  = "Quantile"
      , values_to = "Prediction"
    ) %>% mutate(Prediction = plogis(Prediction))
  
  return(rf_pred)
  
}

fit_model_gbm <- function(best_set.t, train_data, test_data) {
  
  workflow.t    <- best_set.t$workflow[[1]]
  quantile.t    <- best_set.t$quantile
  best_pars.t   <- best_set.t$pars[[1]]
  quantile_name <- paste("Q", paste(quantile.t*100, "%", sep = ""), sep = "")
  
  ## Update the workflow object with the best set of hyperparameters
  model <- workflow.t %>% 
    extract_spec_parsnip() %>% 
    finalize_model(best_pars.t)
  
  workflow.t %<>% update_model(model)
  
  ## Use the entire training dataset to fit the model before testing on holdout data
  final_gbm_fit     <- workflow.t %>% fit(data = train_data)
  
  ## Extract model fit out of the parsnip ecosystem for making predictions
  gbm_extracted_fit <- extract_fit_parsnip(final_gbm_fit)$fit
  
  ## Extract variable importance
  vi_gbm <- lgb.importance(gbm_extracted_fit)
  
  gbm_pred <- predict(
    final_gbm_fit
  , new_data = test_data
  ) %>% as_tibble() %>% 
    rename(!!quantile_name := 1) %>%
    mutate(Method = "gbm") %>% 
    cbind(., test_data %>% dplyr::select(y, weights)) %>%
    left_join(., test_data) %>% 
    mutate(
      Seroprevalence = plogis(y)
      , true_U       = ifelse(Seroprevalence > quantile(Seroprevalence, quantile.t), 1, 0) %>% as.factor()
    ) %>% pivot_longer(
      -c(Method, weights, x1, x2, x3, y, Seroprevalence, true_U) 
      , names_to  = "Quantile"
      , values_to = "Prediction"
    ) %>% mutate(Prediction = plogis(Prediction))
  
  return(gbm_pred)
  
}

