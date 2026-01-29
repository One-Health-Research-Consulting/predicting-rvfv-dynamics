#' Pinball loss metric for quantile regression
#'
#'
#' @title pinball_loss

#' @param truth Real value
#' @param estimate Predicted value
#' @param case_weights Sample size for the left out data
#' @param quantile The given quantile of interest
#' @return Tibble of loss
#' @author Morgan Kain
#' @export

pinball_loss <- function(truth, estimate, case_weights, quantile) {
  delta    <- truth - estimate
  loss     <- ifelse(
    delta >= 0
  , quantile * delta
  , (quantile - 1) * delta
  )
  
  loss_weighted_mean <- sum(loss * case_weights)/sum(case_weights)
  
  loss_weighted_mean
}

pinball_loss_tail <- function(truth, estimate, case_weights, quantile, threshold = 0) {
  idx <- truth > threshold
  if (sum(idx) < 5) return(NA_real_)
  pinball_loss(truth[idx], estimate[idx], case_weights[idx], quantile)
}

score_tau <- function(truth, estimate, case_weights, quantile,
                      threshold = 0.03,
                      lambda = c(0, 0.5, 1, 2)) {
  
  L_all  <- pinball_loss(truth, estimate, case_weights, quantile)
  L_tail <- pinball_loss_tail(truth, estimate, case_weights, quantile, threshold)
  
  if (is.na(L_tail)) {
    out <- rep(L_all, length(lambda))
  } else {
    out <- L_all + lambda * L_tail
  }
  
  names(out) <- paste0("lambda_", lambda)
  out
}

