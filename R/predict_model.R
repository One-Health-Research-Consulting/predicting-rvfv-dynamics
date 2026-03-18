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

predict_model       <- function(fitted_model_tib, predict_data) {

  ## Add in irrelevant id cols if missing to "master" data
  if ("block_id" %notin% names(predict_data)) { predict_data  %<>% mutate(block_id = NA) }
  if ("lon" %notin% names(predict_data)) { predict_data  %<>% mutate(lon = NA) }
  if ("lat" %notin% names(predict_data)) { predict_data  %<>% mutate(lat = NA) }
  
  all_preds <- purrr::map(1:nrow(fitted_model_tib[[1]]), .f = function(i) {
    
  ## Read in this model fit
  modfit        <- readRDS(fitted_model_tib[[1]]$mod_path[i])
  
  ## Build the appropriate data for this bootid / fit
  #this_predict_data <- tibble(raw_id = fitted_model_tib[[1]]$raw_ids[[i]]) %>% left_join(predict_data)
  
  modd <- modfit$full_fitted_workflow[[1]]
  
  quantile.t    <- modfit$quantile
  quantile_name <- paste("Q", paste(quantile.t*100, "%", sep = ""), sep = "")
  
  ## Prepare to predict on the new data with the model recipe extracted from the 
   ## full model fitted workflow
  rec_prep <- extract_recipe(modd) 

  x_new    <- bake(rec_prep, new_data = predict_data)

  ## Get the ranger engine
  eng <- extract_fit_engine(modd)
  
  ## Call ranger directly for quantiles
  pred_q <- predict(
    eng
  , data        = x_new
  , type        = "quantiles"
  , quantiles   = quantile.t
  , num.threads = 1
  )
  
  pred_tibble_rf        <- as_tibble(pred_q$predictions)
  names(pred_tibble_rf) <- quantile_name
  
  rf_pred <- cbind(predict_data, pred_tibble_rf) %>% 
    mutate(Method = "rf", .before = 1) %>% 
    pivot_longer(
        contains("%")
      , names_to  = "Quantile"
      , values_to = "Prediction"
    ) %>%
    relocate(Quantile, Prediction, .after = y)
  
  }) %>% 
    bind_rows() %>%
    mutate(bootid = as.numeric(names(fitted_model_tib)), .before = 1)
  
  return(all_preds)
  
}

## Split up predictions into chunks for parallel processing
prepare_predictions <- function(preds, points_per_chunk) {
  
  preds %<>% 
    group_by(raw_id, Quantile) %>%
    mutate(raw_id_seq = seq(n())) %>%
    rowwise() %>%
    mutate(raw_id_new = paste(raw_id, raw_id_seq, sep = "-"), .after = raw_id) %>% 
    ungroup() %>%
    dplyr::select(-raw_id_seq)
  
  preds.boot <- preds %>% split_tibble(., "bootid")
  
  all.chunks_byboot <- lapply(preds.boot, FUN = function(preds.boot.i) {
  
  uni_id           <- unique(preds.boot.i$raw_id_new)
  id_chunks        <- split(uni_id, ceiling(seq_along(uni_id)/points_per_chunk))
  id_names         <- names(id_chunks) %>% as.list()
  id_chunks        <- purrr::pmap(.l = list(id_chunks, id_names), .f = function(x, y) {
    data.frame(raw_id_new = x, chunk = y)
  }) %>% do.call("rbind", .)
  
  preds.boot.i %>% 
    left_join(., id_chunks) %>%
    split_tibble(., "chunk") %>% tibble() %>% rename(chunk = 1)
  })
  
  purrr::pmap(list(all.chunks_byboot, names(all.chunks_byboot)), .f = function(x, y){
    x %>% mutate(bootid = as.numeric(y), .before = 1)
  }) %>% bind_rows()
  
}
