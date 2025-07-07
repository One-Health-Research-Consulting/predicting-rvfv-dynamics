#' Do the model tuning across the hyperparameter grid and cv folds
#'
#'
#' @title tune_model

#' @param this_quantile 
#' @param folded_data Data cv folds
#' @param prepared_tuning Various components for model tuning from function prepare_for_tuning
#' @return Tibble of tuned models
#' @author Morgan Kain
#' @export

tune_model <- function(this_quantile, folded_data, prepared_tuning) {
  
  source("R_source/pinball_loss.R")
  
  metrics <- metric_set(pinball)
  
  ## RF
  tuned_rf <- tune_grid(
      (prepared_tuning %>% filter(Method == "rf") %>% pull(workflow))[[1]]
    , resamples = folded_data$cv_folds[[1]]
    , grid      = (prepared_tuning %>% filter(Method == "rf", quantile == this_quantile) %>% pull(tune_grid))[[1]]
    , metrics   = metrics)
  
  ## GBM
  tuned_gbm <- tune_grid(
      (prepared_tuning %>% filter(Method == "gbm") %>% pull(workflow))[[1]]
    , resamples = folded_data$cv_folds[[1]]
    , grid      = (prepared_tuning %>% filter(Method == "gbm", quantile == this_quantile) %>% pull(tune_grid))[[1]]
    , metrics   = metrics
    , control   = control_grid(save_pred = TRUE))
  
  return(
    tibble(
      Method      = c("rf", "gbm")
    , quantile    = this_quantile
    , tuned_model = list(tuned_rf, tuned_gbm)
    )
  )
  
}
