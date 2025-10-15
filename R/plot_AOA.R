#' Plot the Area of Applicability for one covariate
#'
#'
#' @title plot_AOA

#' @param env AOA envelope
#' @param fit_data Data used for training
#' @param target_cov Covariate of interest
#' @param cov_levels Covariate leves of Species and Outbreak_Numeric to use for plotting
#' @param 
#'
#' @return tibble of cleaned data
#' @author Morgan Kain
#' @export

plot_AOA <- function(env, fit_data, target_cov, cov_levels) {

env %>% filter(
  Species == cov_levels["Species"], Outbreak_Numeric == cov_levels["Outbreak_Numeric"]
) %>% mutate(
  !!target_cov := ifelse(aoa_flag == 0, NA, get(target_cov))
) %>% {
  ggplot(., aes(lon, lat)) + 
    geom_tile(aes(fill = get(target_cov))) +
    geom_point(
      data = fit_data
    , aes(lon, lat, size = y)
    , alpha = 0.2
    )
}
  
}

