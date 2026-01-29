#' From the fitted model to the full training dataset, predict on either the holdout
#' data or any other data
#'
#'
#' @title build_predictions_wrapper

#' @param fitted_model model fit and all other associated model info in tibble
#' @param predict_data Data to predict for (here data from x-y coords that we dont have y data for)
#' @return Tibble of predictions for the x-y grid
#' @author Morgan Kain
#' @export

build_predictions_wrapper <- function(fitted_model, predict_data) {
 
  fitted_model.rf  <- fitted_model %>% filter(Method == "rf")
  fitted_model.gbm <- fitted_model %>% filter(Method == "gbm")
  
  if (nrow(fitted_model.rf) > 0) {
    model_preds <- predict_model(fitted_model_tib = fitted_model.rf, predict_data = predict_data)
  } else if (nrow(fitted_model.gbm) > 0) {
    model_preds <- predict_model_gbm(fitted_model = fitted_model.gbm, predict_data = predict_data)
  } else {
    break("Unknown Method")
  }
   
}
