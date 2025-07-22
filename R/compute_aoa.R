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

  ## Identify numeric and factor variables
  num_fact <- data.frame(
    var  = names(training_data)
  , type = sapply(training_data, class)
  )
  
  ## Standardize data (Z-score)
  rec <- recipe(~ ., data = training_data) %>%
    step_normalize(all_numeric_predictors()) %>%
    step_dummy(all_nominal_predictors(), one_hot = TRUE) %>%
    prep()
  
  X_train <- bake(rec, training_data)
  X_pred  <- bake(rec, prediction_data)
  
  ## Expand variable importance to dummy vars
  dummy_names  <- num_fact %>% filter(type == "factor") %>% pull(var)
  
  allvar_names <- data.frame(
    dummy = colnames(X_train)
  ) %>% mutate(
    index = seq(n())
  )
  
  dummy_levels <- apply(dummy_names %>% matrix(), 1, FUN = function(x) {
    data.frame(
      var   = x
    , dummy = colnames(X_train)[grepl(x, colnames(X_train))]
    )
  }) %>% do.call("rbind", .) %>%
    rowwise() %>%
    mutate(
      dummy_level = sapply(dummy, FUN = function(x) {
        a <- strsplit(x, "_")[[1]]
        a[length(a)]
      })
    ) %>% ungroup()
  
  var_map <- num_fact %>% left_join(., dummy_levels) %>% 
    mutate(
      dummy_level = ifelse(is.na(dummy_level), var, dummy_level)
      , dummy       = ifelse(is.na(dummy), var, dummy)) 
  
  ## Assign weights by dividing variable importance equally across its dummies
  dummy_weights <- var_map %>%
    group_by(var) %>%
    mutate(n = n()) %>%
    ungroup() %>%
    mutate(weight = vi[var] / n) %>%
    select(dummy_level, weight)
  
  all_var_vals <- var_map %>% left_join(., dummy_weights) %>% 
    left_join(., allvar_names) %>% arrange(index)
  
  ## pull the actual weights now that they are in the right order
  dummy_weights <- all_var_vals$weight
  sqrt_weights  <- sqrt(dummy_weights)
  
  ## Build matrices for aoa calc
  X_train_mat <- as.matrix(X_train)
  X_pred_mat  <- as.matrix(X_pred)
  
  ## Find dummy columns with zero variance in training (unseen levels)
  zero_iqr <- apply(X_train_mat, 2, var) == 0
  if (any(zero_iqr)) {
    warning("Removing zero-variance dummy variables (likely from unseen factor levels in training data): ",
            paste(names(zero_iqr)[zero_iqr], collapse = ", "))
    
    X_train_mat <- X_train_mat[, !zero_iqr, drop = FALSE]
    X_pred_mat  <- X_pred_mat[, !zero_iqr, drop = FALSE]
    sqrt_weights <- sqrt_weights[!zero_iqr]
    
    unseen_dummies <- names(zero_iqr)[zero_iqr]
  }
  
  ## Extract only numeric predictors
  X_train_w <- sweep(as.matrix(X_train_mat), 2, sqrt_weights, `*`)
  X_pred_w  <- sweep(as.matrix(X_pred_mat),  2, sqrt_weights, `*`)
  
  ## Compute robust Mahalanobis distance
  cov_rob <- cov.rob(as.matrix(X_train_w), method = "classical")
  center  <- cov_rob$center
  covmat  <- cov_rob$cov
  
  ## PCA project to estimate distance between training and prediction data points
  pca         <- prcomp(X_train_w, center = TRUE, scale. = FALSE)
  X_train_pca <- pca$x
  X_pred_pca  <- predict(pca, newdata = X_pred_w)
  
  ## Choose top k PCs that explain ~95% variance
  k         <- which(cumsum(pca$sdev^2) / sum(pca$sdev^2) > 0.95)[1]
  X_train_k <- X_train_pca[, 1:k, drop = FALSE]
  X_pred_k  <- X_pred_pca[, 1:k, drop = FALSE]
  
  ## Now safe to use mahalanobis
  mu    <- colMeans(X_train_k)
  Sigma <- cov(X_train_k)
  mdist <- mahalanobis(X_pred_k, center = mu, cov = Sigma)
  
  ## mdist <- mahalanobis(as.matrix(X_pred_w), center, covmat)
  
  ## Compute chi-squared threshold
  p         <- ncol(X_train_w)
  
  ## With Mahalanobis the threshold based on chi-squared quantiles, e.g., with p = 0.95
   ## this gives a 95% confidence region in the multivariate covariate space
  threshold <- qchisq(threshold_p, df = p)
  aoa_flag  <- mdist <= threshold
  
  ## Also flag areas for prediction with a level of a factor not seen in the training data
  if (any(zero_iqr)) {
    unseen_mask <- rowSums(X_pred[, unseen_dummies, drop = FALSE]) > 0
    aoa_flag[unseen_mask] <- FALSE
  }
  
  return(
    cbind(
      prediction_data.all
      , data.frame(
        Method    = method
      , distance  = mdist
      , aoa_flag  = as.numeric(aoa_flag)
      )
    )
  )
  
}


compute_aoa_old <- function(model_fit, training_data, prediction_data.all, method, threshold_p = 0.95) {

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
  
  ## Identify numeric predictors only
#  num_vars   <- training_data %>% select(where(is.numeric)) %>% colnames()
#  vi_numeric <- vi[num_vars]
  
  ## Identify numeric and factor variables
  num_fact <- data.frame(
    var  = names(training_data)
  , type = sapply(training_data, class)
  )
  
  ## Standardize data (Z-score)
  rec <- recipe(~ ., data = training_data) %>%
    step_dummy(all_nominal_predictors(), one_hot = TRUE) %>%
    step_normalize(all_predictors()) %>%
   # step_normalize(all_of(num_vars)) %>%
    prep()
  
  X_train <- bake(rec, training_data)
  X_pred  <- bake(rec, prediction_data)
  
  ## Expand variable importance to dummy vars
  dummy_names <- colnames(X_train)
  var_map     <- tibble(
    dummy    = dummy_names
  , original = gsub("(_.+)$", "", dummy_names) 
  )
  
  ## Assign weights by dividing variable importance equally across its dummies
  dummy_weights <- var_map %>%
    group_by(original) %>%
    mutate(n = n()) %>%
    ungroup() %>%
    mutate(weight = vi[original] / n) %>%
    select(dummy, weight) %>%
    deframe()
  
  ## 
  dummy_weights <- dummy_weights[dummy_names]
  sqrt_weights  <- sqrt(dummy_weights)
  
  ## Extract only numeric predictors
#  X_train_num <- X_train %>% select(all_of(num_vars))
#  X_pred_num  <- X_pred %>% select(all_of(num_vars))
  
  ## Apply variable importance as weights
#  sqrt_vi_numeric <- sqrt(vi_numeric)
#  X_train_w <- sweep(X_train_num, 2, sqrt_vi_numeric, `*`)
#  X_pred_w  <- sweep(X_pred_num,  2, sqrt_vi_numeric, `*`)
  
  X_train_w <- sweep(as.matrix(X_train), 2, sqrt_weights, `*`)
  X_pred_w  <- sweep(as.matrix(X_pred),  2, sqrt_weights, `*`)
  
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
        Method    = method
      , distance  = mdist
      , aoa_flag  = as.numeric(aoa_flag)
      , used_vars = dummy_names
      )
    )
  )
  
}
