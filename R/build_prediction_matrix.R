#' Build prediction matrix and data frame for correlation figure
#'
#'
#' @title build_prediction_matrix

#' @param fitted_model Tibble of fitted model output from function fit_model
#' @return Tibble of two matrices
#' @author Morgan Kain
#' @export

build_prediction_matrix <- function(fitted_model) {
  
  prediction_matrix <- fitted_model %>% 
    dplyr::select(-c(weights, y, true_U)) %>%
    pivot_wider(names_from = Quantile, values_from = Prediction)
  
  pred_compare_test_cor <- fitted_model %>%
    pivot_wider(
      c(Method, weights, x1, x2, x3, y, Seroprevalence, true_U) 
      , names_from  = "Quantile"
      , values_from = "Prediction"
    ) 
  
  return(
    tibble(
      prediction_matrix     = prediction_matrix %>% list()
    , pred_compare_test_cor = pred_compare_test_cor %>% list()
    )
  )
  
}
