#' Evaluate the model for a given set of hyperparameters and CV fold. This pulls
#' out the key pieces of tune::tune_grid while allowing for targets integration
#'
#'
#' @title custom_alt_tune_grid

#' @param tuning.t Workflows for a given Method across quantiles
#' @param folds.t CV fold
#' @return Tibble of loss | 
#' @author Morgan Kain
#' @export

custom_alt_tune_grid <- function(tuning.t, folds.t) {
  
  workflow.t <- tuning.t$workflow[[1]]
  quantile.t <- tuning.t$quantile
  grid.t     <- tuning.t$tune_grid[[1]]
  
 this_quant_fits <- purrr::map(1:nrow(grid.t), .f = function(i) {
    
    grid.tt <- grid.t[i, ]
  
  ## Update workflow for this CV-fold hyperparameter combination
  model <- workflow.t %>% 
    extract_spec_parsnip() %>% 
    finalize_model(grid.tt)
  
  workflow.t %<>% update_model(model)
  
  ## Extract the testing data
  pred_to <- assessment(folds.t$splits[[1]])
  
  ## Fit on training data
  trained <- fit(workflow.t, data = analysis(folds.t$splits[[1]]))
  
  ## Predict on testing data
  preds <- predict(trained, new_data = assessment(folds.t$splits[[1]]))
  
  pred_to %<>% cbind(., preds) %>% 
    mutate(y = plogis(y), .pred = plogis(.pred))
  
  ## Compute metric
  pred_loss <- pinball_loss(
    truth        = pred_to$y
  , estimate     = pred_to$.pred
  , case_weights = as.numeric(pred_to$weights)
  , quantile     = quantile.t
  )
  
  grid.tt %>% mutate(fold = folds.t$id, quantile = quantile.t, loss = pred_loss)
  
})
 
 this_quant_fits %>% do.call("rbind", .)
   
}
