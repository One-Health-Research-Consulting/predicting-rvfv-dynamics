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

