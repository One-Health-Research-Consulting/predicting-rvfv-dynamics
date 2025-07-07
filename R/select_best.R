#' Pull out the best set of hyperparameters for all quantiles for a given method
#'
#'
#' @title select_best

#' @param loss_measures Loss for all hyperparameters for all quantiles
#' @return Tibble of quantile and set of best hyperparameters
#' @author Morgan Kain
#' @export

select_best_rf  <- function(loss_measures) {
  
  loss_measures %>% 
    group_by(trees, mtry, min_n, quantile) %>% 
    summarize(loss = mean(loss)) %>% 
    arrange(loss) %>% group_by(quantile) %>% 
    dplyr::slice(1) %>% 
    dplyr::select(-loss) %>%
    relocate(quantile, .before = 1) %>% 
    mutate(
      pars = tibble(trees = trees, mtry = mtry, min_n = min_n) %>% list() 
    ) %>% dplyr::select(-c(trees, mtry, min_n))
  
}

select_best_gbm <- function(loss_measures) {
  
  loss_measures %>% 
    group_by(trees, tree_depth, learn_rate, min_n, loss_reduction, mtry, quantile) %>% 
    summarize(loss = mean(loss)) %>% 
    arrange(loss) %>% group_by(quantile) %>% 
    dplyr::slice(1) %>% 
    dplyr::select(-loss) %>%
    relocate(quantile, .before = 1) %>% 
    mutate(
      pars = tibble(trees = trees, tree_depth = tree_depth
                  , learn_rate = learn_rate, min_n = min_n
                  , loss_reduction = loss_reduction, mtry = mtry) %>% list() 
    ) %>% dplyr::select(-c(trees, tree_depth, learn_rate, min_n, loss_reduction, mtry))
  
}
