#' Evaluate the model for a given set of hyperparameters and CV fold. This pulls
#' out the key pieces of tune::tune_grid while allowing for targets integration
#'
#'
#' @title custom_alt_tune_grid

#' @param tuning.t Workflows for a given Method across quantiles
#' @param grid.t Hyperparameter grid
#' @param folds.t CV fold
#' @return Tibble of loss | 
#' @author Morgan Kain
#' @export

custom_alt_tune_grid <- function(tuning.t, grid.t, folds.t) {
  
  workflow.t <- tuning.t$workflow[[1]]
  quantile.t <- tuning.t$quantile
  
  ## Update workflow for this CV-fold hyperparameter combination
  model <- workflow.t %>% 
    extract_spec_parsnip() %>% 
    finalize_model(grid.t)
  
  workflow.t %<>% update_model(model)
  
  ## Extract the testing data
  pred_to <- folds.t$splits[[1]][1]$data %>% mutate(fit_to = seq(n())) %>%
    left_join(., data.frame(
      fit_to = folds.t$splits[[1]][2]$in_id
      , in_t   = 1
    )) %>% filter(is.na(in_t)) %>% 
    dplyr::select(-c(fit_to, in_t))
  
  ## Fit on training data
  trained <- fit(workflow.t, data = analysis(folds.t$splits[[1]]))
  
  ## Predict on testing data
  preds <- predict(trained, new_data = assessment(folds.t$splits[[1]]))
  
  pred_to %<>% cbind(., preds)
  
  ## Compute metric
  pred_loss <- pinball_loss(
    truth        = pred_to$y
  , estimate     = pred_to$.pred
  , case_weights = as.numeric(pred_to$weights)
  , quantile     = quantile.t
  )
  
  grid.t %>% mutate(fold = folds.t$id, quantile = quantile.t, loss = pred_loss)
  
}

