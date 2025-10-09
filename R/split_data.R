#' Split data into training and test data
#'
#'
#' @title split_data

#' @param dat Either simulated or empirical data. Tibble of three columns (see output from simulate_example_data)
#' @param holdout_proportion proportion of data to hold out 
#' @return Tibble containing training and test data
#' @author Morgan Kain
#' @export

split_data_simulated <- function(dat, holdout_proportion) {
 
  #### Prep data for tree based options -------------------------------------------
  sim_data.f <- dat$data_for_fitting[[1]] 
  sim_data   <- sim_data.f %>% 
    dplyr::select(-c(point_id, x_coord, y_coord, y_prop, pres_pred, epi_pred
                     , extra_pred, has_rift, epi_p, epi, active_epi)) %>%
    mutate(weights = frequency_weights(n)) %>%
    dplyr::select(-n)
  
  #### Split data into training and test sets -------------------------------------
  data_split <- initial_split(sim_data, prop = 1 - holdout_proportion)
  train_data <- training(data_split)
  test_data  <- testing(data_split)
  
  return(
    tibble(
      train_data = train_data %>% list()
    , test_data  = test_data %>% list()
    )
  )
   
}

split_data_empirical <- function(dat, holdout_proportion) {
  
  #### Prep data for tree based options -------------------------------------------
  sim_data.f <- dat$data_for_fitting[[1]] 
  sim_data   <- sim_data.f %>% 
    mutate(weights = frequency_weights(N)) %>%
    dplyr::select(-N)
  
  #### Split data into training and test sets -------------------------------------
  data_split <- initial_split(sim_data, prop = 1 - holdout_proportion)
  train_data <- training(data_split)
  test_data  <- testing(data_split)
  
  return(
    tibble(
      train_data = train_data %>% list()
      , test_data  = test_data %>% list()
    )
  )
  
}
