#' From the fitted model to the full training dataset, predict on either the holdout
#' data or any other data
#'
#'
#' @title predict_model

#' @param fitted_model_tib model fit and all other associated model info in tibble
#' @param predict_data Data to predict for
#' @return Tibble of predictions for each holdout data point across all quantiles
#' @author Morgan Kain
#' @export

predict_model_rf <- function(fitted_model_tib, predict_data) {

  modd <- fitted_model_tib$full_fitted_workflow[[1]]
  
  ## Add in irrelevant id cols if missing
  if ("block_id" %notin% names(predict_data)) {
    predict_data  %<>% mutate(block_id = NA)
  }
  if ("lon" %notin% names(predict_data)) {
    predict_data  %<>% mutate(lon = NA)
  }
  if ("lat" %notin% names(predict_data)) {
    predict_data  %<>% mutate(lat = NA)
  }
  
  quantile.t    <- fitted_model_tib$quantile
  quantile_name <- paste("Q", paste(quantile.t*100, "%", sep = ""), sep = "")
  
  ## Prepare to predict on the new data with the model recipe extracted from the 
   ## full model fitted workflow
  rec_prep <- extract_recipe(modd) 
  x_new    <- bake(rec_prep, new_data = predict_data)
  
  ## Drop outcome / weights if present -- not used in prediction
  x_new <- dplyr::select(x_new, -any_of(c("y")), -where(hardhat::is_case_weights))
  
  ## Get the ranger engine
  eng <- extract_fit_engine(modd)
  
  ## Call ranger directly for quantiles
  pred_q <- predict(
    eng
  , data = x_new
  , type = "quantiles"
  , quantiles = quantile.t
  )
  
  pred_tibble_rf        <- as_tibble(pred_q$predictions)
  names(pred_tibble_rf) <- quantile_name
  
  rf_pred <- cbind(predict_data, pred_tibble_rf) %>% 
    mutate(Method = "rf", .before = 1) %>% 
    pivot_longer(
        contains("%")
      , names_to  = "Quantile"
      , values_to = "Prediction"
    ) %>% mutate(Prediction = plogis(Prediction))
  
  return(rf_pred)
  
}

predict_model_gbm <- function(fitted_model_tib, predict_data) {
  
  modd <- fitted_model_tib$fitted_model[[1]]
  
  ## Add in irrelevant id cols if missing
  if ("block_id" %notin% names(predict_data)) {
    predict_data  %<>% mutate(block_id = NA)
  }
  if ("lon" %notin% names(predict_data)) {
    predict_data  %<>% mutate(lon = NA)
  }
  if ("lat" %notin% names(predict_data)) {
    predict_data  %<>% mutate(lat = NA)
  }
  
  quantile.t    <- fitted_model_tib$quantile
  quantile_name <- paste("Q", paste(quantile.t*100, "%", sep = ""), sep = "")
  
  gbm_pred <- predict(
      modd
    , new_data = predict_data
  ) %>% as_tibble() %>% 
    rename(!!quantile_name := 1) %>%
    mutate(Method = "gbm") %>% 
    cbind(., predict_data) %>% 
    pivot_longer(
        contains("%")
      , names_to  = "Quantile"
      , values_to = "Prediction"
    ) %>% mutate(Prediction = plogis(Prediction))
  
  return(gbm_pred)
  
}

## Split up predictions into chunks for parallel processing
prepare_predictions <- function(preds, points_per_chunk) {
  
  uni_id           <- preds$point_id %>% unique()
  id_chunks        <- split(uni_id, ceiling(seq_along(uni_id)/points_per_chunk))
  id_names         <- names(id_chunks) %>% as.list()
  id_chunks        <- purrr::pmap(.l = list(id_chunks, id_names), .f = function(x, y) {
    data.frame(point_id = x, chunk = y)
  }) %>% do.call("rbind", .)
  
  preds %>% 
    left_join(., id_chunks) %>%
    split_tibble(., "chunk") %>% tibble() %>% rename(chunk = 1)
  
}
