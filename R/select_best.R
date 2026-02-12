#' Pull out the best set of hyperparameters for all quantiles for a given method
#'
#'
#' @title select_best

#' @param loss_measures Loss for all hyperparameters for all quantiles
#' @return Tibble of quantile and set of best hyperparameters
#' @author Morgan Kain
#' @export

select_best <- function(loss_measures) {
  
  loss_measures %>% 
    group_by(across(c(-loss, -fold))) %>% 
    summarize(loss = mean(loss, na.rm = T)) %>% 
    arrange(loss) %>% 
    group_by(bootid, quantile, eval_scale, lambda) %>% 
    dplyr::slice(1) %>% 
    dplyr::select(-loss) %>%
    relocate(quantile, .before = 1) %>% 
    ungroup() %>%
    nest(params = -c(bootid, quantile, eval_scale, lambda))

}
