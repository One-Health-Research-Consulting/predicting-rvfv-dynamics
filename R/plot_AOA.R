#' Plot the Area of Applicability for one covariate
#'
#'
#' @title plot_AOA

#' @param env AOA envelope
#' @param target_cov Covariate of interest
#' @param 
#'
#' @return tibble of cleaned data
#' @author Morgan Kain
#' @export

plot_AOA <- function(env, target_cov) {

  aoa_gg <- env %>% filter(Species == unique(Species)[1]) %>% mutate(
    !!target_cov := ifelse(aoa_flag == 0, NA, get(target_cov))
  ) %>% {
    ggplot(., aes(lon, lat)) + 
      geom_tile(aes(fill = get(target_cov))) +
      scale_fill_viridis_b() 
  }
  
  return(tibble(aoa_plot = aoa_gg %>% list()))
  
}

