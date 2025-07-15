#' Compute area of applicability analysis
#'
#'
#' @title compute_aoa

#' @param model_fit fitted model (because all quantiles use the same data, can just send in one)
#' @param training_data data used to train model
#' @param prediction_data.all all data (here the map)
#' @param method which modeling method
#' @param threshold_p threshold quantile outside of which we assume data is too far outside for prediction
#' @return Tibble containing training and test data
#' @author Morgan Kain
#' @export

compute_aoa <- function(model_fit, training_data, prediction_data.all, method, threshold_p = 0.95) {

  ## Extract variable importance
  if (method == "rf") {
    vi <- model_fit$fit$variable.importance
    if (is.null(vi)) stop("Variable importance could not be extracted from the model.")
    vi <- vi / sum(vi)  ## normalize to sum to 1
  } else if (method == "gbm") {
    vi <- lgb.importance(model_fit$fit)
    vi.t <- vi$Gain
    names(vi.t) <- vi$Feature
    if (is.null(vi)) stop("Variable importance could not be extracted from the model.")
    vi <- vi.t / sum(vi.t)  ## normalize to sum to 1
  } else {
    stop("Method not known")
  }
  
  ## Ensure variable order consistency
  predictors      <- names(vi)
  training_data   <- training_data %>% dplyr::select(all_of(predictors))
  prediction_data <- prediction_data.all %>% dplyr::select(all_of(predictors))
  
  ## Standardize data (Z-score)
  rec <- recipe(~ ., data = training_data) %>%
    step_normalize(all_predictors()) %>%
    prep()
  
  X_train <- bake(rec, training_data)
  X_pred  <- bake(rec, prediction_data)
  
  ## Apply variable importance as weights
  sqrt_vi   <- sqrt(vi[predictors])
  X_train_w <- sweep(X_train, 2, sqrt_vi, `*`)
  X_pred_w  <- sweep(X_pred,  2, sqrt_vi, `*`)
  
  ## Compute robust Mahalanobis distance
  cov_rob <- cov.rob(as.matrix(X_train_w), method = "mcd")
  center  <- cov_rob$center
  covmat  <- cov_rob$cov
  
  mdist <- mahalanobis(as.matrix(X_pred_w), center, covmat)
  
  ## Compute chi-squared threshold
  p         <- ncol(X_train_w)
  
  ## With Mahalanobis the threshold based on chi-squared quantiles, e.g., with p = 0.95
   ## this gives a 95% confidence region in the multivariate covariate space
  threshold <- qchisq(threshold_p, df = p)
  aoa_flag  <- mdist <= threshold

  return(
    cbind(
      prediction_data.all
    , data.frame(
        Method   = method
      , distance = mdist
      , aoa_flag = as.numeric(aoa_flag)
      )
    )
  )
  
}
