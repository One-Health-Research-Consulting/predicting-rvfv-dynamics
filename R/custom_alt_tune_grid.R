#' Evaluate the model for a given set of hyperparameters and CV fold. This pulls
#' out the key pieces of tune::tune_grid while allowing for targets integration
#'
#'
#' @title custom_alt_tune_grid

#' @param tuning.t Workflows for a given Method across quantiles
#' @param folds.t CV fold
#' @param grid.t hyperparameter set
#' @param round fine or coarse, hyperparameter selection proceeds a bit differently depending on the choice
#' @param fitting_scale identifier to classify fit -- what scale was used in fitting
#' @param use_lat_lon identifier to classify fit -- was lat and lon used as covariates
#' @param hypergrid_id identifier for the hyper set that was used
#' @param outpath where to save files
#' @param overwrite boolean to decide if to write over a previously saved output
#' @return Tibble of loss | 
#' @author Morgan Kain
#' @export

custom_alt_tune_grid <- function(tuning.t, folds.t, grid.t, round, fitting_scale, use_lat_lon, hypergrid_id, outpath, overwrite) {
  
  workflow.t <- tuning.t$workflow[[1]]
  quantile.t <- tuning.t$quantile[[1]]

  if (round == "coarse") {
    fitname    <- names(grid.t)
    grid.t     <- grid.t[[1]] %>% dplyr::select(-chunk_up) 
    ## Possible lambdas
    lambda_vec <- c(0, 0.5, 1, 2)
  } else if (round == "fine") {
    grid.t     <- tuning.t$tune_grid[[1]] %>% dplyr::select(-quantile)
    fitname    <- tuning.t$quantile
  } else {
    stop("Choose fine or coarse for round")
  }
  
  ## Set filenames
  save_filename <- paste(
    outpath
    , "/"
    , "tuning_"
    , round
    , "_"
    , folds.t$id
    , "_"
    , fitname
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
  
 this_quant_fits <- purrr::map(1:nrow(grid.t), .f = function(i) {
    
  grid.tt <- grid.t[i, ]
  if (round == "fine") {
    lambda_vec <- grid.tt$lambda
    eval_scale <- grid.tt$eval_scale
    grid.tt    <- grid.tt %>% dplyr::select(-lambda, -eval_scale)
  }
  
  ## Update workflow for this CV-fold hyperparameter combination
  model <- workflow.t %>% 
    extract_spec_parsnip() %>% 
    finalize_model(grid.tt)
  
  workflow.t %<>% update_model(model)
  
  ## Extract the testing data
  pred_to <- assessment(folds.t$splits[[1]])
  
  ## Fit on training data
  trained <- fit(workflow.t, data = analysis(folds.t$splits[[1]]))

  ## Extract the fit
  fit_parsnip <- workflows::extract_fit_parsnip(trained)
  fit_ranger  <- fit_parsnip$fit
  
  ## Get the recipe and bake on the data for asessement
  mold   <- workflows::extract_mold(trained)
  forged <- hardhat::forge(new_data = pred_to, blueprint = mold$blueprint)
  X_new  <- forged$predictors
  
  ## Predict on testing data
  rp <- predict(
    fit_ranger
  , data        = X_new
  , type        = "quantiles"
  , quantiles   = quantile.t
  )
  
  ## Predictions
  q_hat <- rp$predictions
  
  ## Compute metric
 if (round == "coarse") {
   pred_loss <- apply(seq_along(quantile.t) %>% matrix(), 1, FUN = function(j) {
    
    tau <- quantile.t[j]
    
    ## Tail emphasis only for high quantiles (example)
    if (tau >= 0.8) {
      a <- score_tau(
        truth        = pred_to$y
      , estimate     = q_hat[, j]
      , case_weights = as.numeric(pred_to$weights)
      , quantile     = tau
      , threshold    = qlogis(0.05)  
      , lambda       = lambda_vec   
      )
      a <- data.frame(loss = a) %>% mutate(lambda = lambda_vec) %>%
        mutate(eval_scale = "logit", .before = 1)
      rownames(a) <- NULL
      
      b <- score_tau(
          truth        = pred_to$y %>% plogis()
        , estimate     = q_hat[, j] %>% plogis()
        , case_weights = as.numeric(pred_to$weights)
        , quantile     = tau
        , threshold    = 0.05  
        , lambda       = lambda_vec   
      )
      b <- data.frame(loss = b) %>% mutate(lambda = lambda_vec) %>%
        mutate(eval_scale = "prob", .before = 1)
      rownames(b) <- NULL
    } else {
      a <- pinball_loss(
        truth        = pred_to$y
      , estimate     = q_hat[, j]
      , case_weights = as.numeric(pred_to$weights)
      , quantile     = tau
      )
      a <- data.frame(loss = a) %>% mutate(lambda = 0) %>%
        mutate(eval_scale = "logit", .before = 1)
      rownames(a) <- NULL
      
      b <- pinball_loss(
        truth        = pred_to$y %>% plogis()
      , estimate     = q_hat[, j] %>% plogis()
      , case_weights = as.numeric(pred_to$weights)
      , quantile     = tau
      )
      b <- data.frame(loss = b) %>% mutate(lambda = 0) %>%
        mutate(eval_scale = "prob", .before = 1)
      rownames(b) <- NULL
    }
    rbind(a, b) %>% mutate(quantile = tau, .before = 1)
  }) %>% do.call("rbind", .)
 } else {
   pred_loss <- apply(seq_along(quantile.t) %>% matrix(), 1, FUN = function(j) {
     
     tau <- quantile.t[j]
     
     ## Adjustments based on which coarse fit choices we are now using for this fine fit
     if (eval_scale == "prob") {
      pred_to <- pred_to %>% mutate(y = plogis(y))
      q_hat   <- plogis(q_hat)
      threshh <- 0.05
     } else {
      threshh <- qlogis(0.05)
     }
     
     ## Tail emphasis only for high quantiles (example)
     if (tau >= 0.8) {
       a <- score_tau(
           truth        = pred_to$y
         , estimate     = q_hat[, j]
         , case_weights = as.numeric(pred_to$weights)
         , quantile     = tau
         , threshold    = threshh
         , lambda       = lambda_vec   
       )
       a <- data.frame(loss = a) %>% mutate(lambda = lambda_vec) %>%
         mutate(eval_scale = eval_scale, .before = 1)
       rownames(a) <- NULL
     } else {
       a <- pinball_loss(
           truth        = pred_to$y
         , estimate     = q_hat[, j]
         , case_weights = as.numeric(pred_to$weights)
         , quantile     = tau
       )
       a <- data.frame(loss = a) %>% mutate(lambda = 0) %>%
         mutate(eval_scale = eval_scale, .before = 1)
       rownames(a) <- NULL
     }
     a %>% mutate(quantile = tau, .before = 1)
   }) %>% do.call("rbind", .) 
 }

  cbind(pred_loss, grid.tt) %>% 
    mutate(fold = folds.t$id, .before = 1)
  
})
 
 all_quant_fits  <- this_quant_fits %>% do.call("rbind", .)
 
 saveRDS(all_quant_fits, save_filename)
 
 return(save_filename)
   
}
