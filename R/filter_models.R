#' Load fitted models and filter to just fitting parameters of interest for making CDFs etc
#'
#'
#' @title filter_models

#' @param models_list list of pointers to saved model fits
#' @param lambda_d desired lambda to use for model fitting
#' @param fitscale_d desired scale of seroprevalence for model fitting
#' @return Tibble of model fits
#' @author Morgan Kain
#' @export

filter_models <- function(models_list, lambda_d, fitscale_d) {
  all_fits <- purrr::map(models_list, .f = function(x){readRDS(x)}) %>% bind_rows()
  all_fits %>% filter(
    ## Need to adjust to 0.7
    !(quantile >= 0.7 & lambda != lambda_d)
  , eval_scale == fitscale_d
  )
}

