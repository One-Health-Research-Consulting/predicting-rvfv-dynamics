#' Calculate the Continuous Ranked Probability Score on the holdout data
#'
#'
#' @title generate_crps_metric

#' @param dat True values of the holdout dataset
#' @param preds cdf and pdf predictions
#' @return Tibble of overall model performance on holdout data
#' @author Morgan Kain
#' @export

generate_crps_metric <- function(dat, preds) {
  
    ## Extract just the held out data and join in the real data
    preds %<>% 
     filter(point_id %in% dat$point_id) %>%
     left_join(., dat %>% dplyr::select(point_id, y) %>% 
                 rename(true = y) %>% mutate(true = plogis(true)), by = "point_id")
  
    ## Assuming equidistant grid for all cdfs
    x_diff <- preds$Prediction[2] - preds$Prediction[1]
    
    crps_full <- preds %>% mutate(
      ## step function: 1 if x >= y_obs, 0 otherwise
      step_func = ifelse(Prediction >= true, 1, 0)
      ## Integrand of CRPS formula
    , inte      = (cdf - step_func)^2
    ) %>% 
      group_by(Method, point_id) %>% 
      summarize(
        ## Sum of distances
        crps      = sum(inte) * x_diff 
      ) %>% left_join(
        ., dat, by = "point_id"
      )

    return(crps_full)
    
  }
