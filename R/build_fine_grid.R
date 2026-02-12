#' Build Fine Grid. Create a finer hyperparameter search grid around the best parameters from the first step
#'
#'
#' @title build_fine_grid

#' @param coarse_tune loss for first hyperparameter tuning step
#' @param grid_size number of hyperparameter sets
#' @return Tibble of loss 
#' @author Morgan Kain
#' @export

build_fine_grid <- function(coarse_tune, grid_size) {
  
  best_set <- coarse_tune %>% 
    group_by(across(c(-loss, -fold))) %>% 
    summarize(loss = mean(loss, na.rm = T)) %>% 
    arrange(loss) %>% 
    group_by(bootid, quantile, eval_scale, lambda) %>% 
    dplyr::slice(1) %>% 
    dplyr::select(-loss) %>%
    relocate(quantile, .before = 1) %>%
    ungroup()
  
  fine_grid <- purrr::map(1:nrow(best_set), .f = function(i) {
    
    qset <- best_set[i, ] %>% dplyr::select(-index)
    
    rset <- qset %>%
      group_by(bootid, quantile, eval_scale, lambda) %>%
      summarise(
        across(where(is.numeric), list(
            lower = ~ mean(.x) * 0.85
          , upper = ~ mean(.x) * 1.15
        )
      , .names = "{.col}_{.fn}")
      ) %>% 
      pivot_longer(
        cols         = -c(bootid, quantile, eval_scale, lambda)
      , names_to     = c("variable", ".value")
      , names_pattern = "^(.*)_(lower|upper)$"
      ) %>% ungroup()
    
    param_list <- pmap(rset %>% dplyr::select(-c(bootid, quantile, eval_scale, lambda)), function(variable, lower, upper) {
      new_quant_param(
        type      = "double"
      , range     = c(lower, upper)
      , inclusive = c(TRUE, TRUE)
      , trans     = NULL
      )
    }) %>% set_names(rset$variable)
    
    new_grid <- parameters(param_list) %>% 
      grid_space_filling(., size = grid_size) %>%
      mutate(across(contains(c("trees", "min_n", "mtry", "max.depth")), ~ round(.))) %>%
      filter_grid(., 60)
    
    new_grid %>% mutate(
      bootid     = qset$bootid
    , quantile   = qset$quantile
    , eval_scale = qset$eval_scale
    , lambda     = qset$lambda
    , .before = 1)
    
  }) %>% 
    bind_rows()
  
  fine_grid
    
}

## drop off some particularly insensible parameter combinations
filter_grid <- function(grid, p) {
  
  mtry_small <- max(3L, floor(0.30 * p))
  
    grid %>%
      dplyr::filter(
        ## If mtry is small, need many trees
        !(mtry <= mtry_small & trees < 2000)
        
        ## If sample fraction is small, need many trees
      , !(sample.fraction <= 0.55 & trees < 2500)
      , !(sample.fraction <= 0.45 & trees < 4000)
        
        ## If min_n is very small, need many trees for quantile stability
      , !(min_n <= 5  & trees < 3000)
      , !(min_n <= 10 & trees < 2000)
        
        ## Only forbid the truly "spiky" corner when multiple hyperparameters are extreme
      , !(min_n <= 5 & mtry <= mtry_small & sample.fraction <= 0.45 & trees < 4000)
      )
    
}

