#' Build prediction matrix and data frame for correlation figure
#'
#'
#' @title build_prediction_matrix

#' @param preds Tibble of fitted model output from function fit_model
#' @return Tibble of two matrices
#' @author Morgan Kain
#' @export

build_prediction_matrix <- function(preds) {
  
  prediction_matrix <- preds %>% 
    filter(data_type == "test") %>%
    dplyr::select(Method, holdout_id, contains("coord"), x1, x2, x3, weights, Quantile, Prediction) %>%
    pivot_wider(names_from = Quantile, values_from = Prediction)
  
  return(
    tibble(
      prediction_matrix = prediction_matrix %>% list()
    )
  )
  
}
