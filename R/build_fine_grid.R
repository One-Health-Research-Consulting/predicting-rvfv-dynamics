#' Build Fine Grid. Create a finer hyperparameter search grid around the best parameters from the first step
#'
#'
#' @title build_fine_grid

#' @param coarse_tune loss for first hyperparameter tuning step
#' @param grid_size number of hyperparameter sets
#' @param model which model type
#' @return Tibble of loss 
#' @author Morgan Kain
#' @export

build_fine_grid <- function(coarse_tune, grid_size, model) {
  
  best_set <- coarse_tune %>% 
    group_by(across(c(-loss, -fold))) %>% 
    summarize(loss = mean(loss, na.rm = T)) %>% 
    arrange(loss) %>% 
    group_by(quantile) %>% 
    dplyr::slice(1) %>% 
    dplyr::select(-loss) %>%
    relocate(quantile, .before = 1)
  
  fine_grid <- purrr::map(1:nrow(best_set), .f = function(i) {
    
    qset <- best_set[i, ]
    
    rset <- qset %>%
      group_by(quantile) %>%
      summarise(
        across(where(is.numeric), list(
            lower = ~ mean(.x) * 0.95
          , upper = ~ mean(.x) * 1.05
        )
      , .names = "{.col}_{.fn}")
      ) %>% 
      pivot_longer(
        cols = -quantile
      , names_to = c("variable", ".value")
      , names_pattern = "^(.*)_(lower|upper)$"
      )
    
    param_list <- pmap(rset %>% dplyr::select(-quantile), function(variable, lower, upper) {
      new_quant_param(
        type      = "double"
      , range     = c(lower, upper)
      , inclusive = c(TRUE, TRUE)
      , trans     = NULL
      )
    }) %>% set_names(rset$variable)
    
    new_grid <- parameters(param_list) %>% 
      grid_max_entropy(., size = grid_size) %>%
      filter_grid(., model)
    
    new_grid %>% mutate(quantile = qset$quantile, .before = 1)
    
  }) 
  
  fine_grid %>% 
    do.call("rbind", .) %>% 
    mutate(across(contains(c("trees", "min_n", "mtry", "tree_depth")), ~ round(.)))
  
}

## drop off some particularly insensible parameter combinations
filter_grid <- function(grid, model) {
  
  if (model == "gbm") {
    
    grid %>% 
      dplyr::filter(
      !(tree_depth >= 8 & learn_rate >= 0.05),
      !(tree_depth >= 8 & min_n < 120),
      !(sample_size <= 0.68 & trees < 1800)
    )
    
  } else {
    
    grid %>%
      dplyr::filter(
        ## If very small mtry, demand more trees and more data per tree
        !(mtry <= max(3L, floor(0.30 * 19)) & trees < 1500)
        , !(mtry <= max(3L, floor(0.30 * 19)) & sample_size < 0.70)
        ## Deep sampling shrinkage: if you sample few rows, use more trees
        , !(sample_size <= 0.65 & trees < 1500)
        ## Tiny leaves + tiny mtry is usually too spiky
        , !(min_n < 20 & mtry <= max(3L, floor(0.30 * 19)))
        ## Very small min_n needs enough trees to stabilize quantiles
        , !(min_n < 20 & trees < 1500)
      )
    
  }
  
}

