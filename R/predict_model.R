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

  modd <- fitted_model_tib$fitted_model[[1]]$fit
  
  quantile.t    <- fitted_model_tib$quantile
  quantile_name <- paste("Q", paste(quantile.t*100, "%", sep = ""), sep = "")
  
  preds_rf_test <- predict(
      modd
    , data      = predict_data %>% 
      mutate(weights = frequency_weights(n)) %>%
      dplyr::select(-n)
    , type      = "quantiles"
    , quantiles = quantile.t
  )
  
  pred_tibble_rf        <- as_tibble(preds_rf_test$predictions)
  names(pred_tibble_rf) <- quantile_name
  
  rf_pred <- cbind(predict_data, pred_tibble_rf) %>% 
    mutate(Method = "rf", .before = 1) %>%
    mutate(
      Seroprevalence = plogis(y)
      , true_U         = ifelse(Seroprevalence > quantile(Seroprevalence, quantile.t, na.rm = T), 1, 0) %>% as.factor()
    ) %>% pivot_longer(
        contains("%")
      , names_to  = "Quantile"
      , values_to = "Prediction"
    ) %>% mutate(Prediction = plogis(Prediction))
  
  return(rf_pred)
  
}

predict_model_gbm <- function(fitted_model_tib, predict_data) {
  
  modd <- fitted_model_tib$fitted_model[[1]]
  
  quantile.t    <- fitted_model_tib$quantile
  quantile_name <- paste("Q", paste(quantile.t*100, "%", sep = ""), sep = "")
  
  gbm_pred <- predict(
      modd
    , new_data = predict_data %>% 
      mutate(weights = frequency_weights(n)) %>%
      dplyr::select(-n)
  ) %>% as_tibble() %>% 
    rename(!!quantile_name := 1) %>%
    mutate(Method = "gbm") %>% 
    cbind(., predict_data) %>%
    mutate(
      Seroprevalence = plogis(y)
    , true_U       = ifelse(Seroprevalence > quantile(Seroprevalence, quantile.t, na.rm = T), 1, 0) %>% as.factor()
    ) %>% pivot_longer(
        contains("%")
      , names_to  = "Quantile"
      , values_to = "Prediction"
    ) %>% mutate(Prediction = plogis(Prediction))
  
  return(gbm_pred)
  
}

## Split up predictions into chunks for parallel processing
prepare_predictions <- function(preds) {
  
  points_per_chunk <- 90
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
