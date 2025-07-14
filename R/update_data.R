#' Add details about which data were chosen as training and which were chosen as test
#' 
#'
#' @title simulate_example_data

#' @param dat Either simulated or empirical data
#' @param splitted_data data split
#' @return Tibble of data with ids on what data points were held out for testing
#' @author Morgan Kain
#' @export

update_data <- function(dat, splitted_data) {
  
  dat$data_for_prediction <- (dat$data_for_fitting[[1]] %>% 
                                          left_join(
                                            .
                                            , splitted_data$test_data[[1]] %>% mutate(data_type = "test", holdout_id = seq(n())) %>%
                                              dplyr::select(-weights)) %>%
                                          mutate(data_type = ifelse(is.na(data_type), "training", data_type))) %>% list()
  
  return(dat)
  
}

