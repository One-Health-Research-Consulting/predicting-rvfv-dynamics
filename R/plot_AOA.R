#' Plot the Area of Applicability for one covariate
#'
#'
#' @title plot_AOA

#' @param env AOA envelope
#' @param target_cov Covariate of interest
#' @param cov_levels Covariate leves of Species and Outbreak_Numeric to use for plotting
#' @param 
#'
#' @return tibble of cleaned data
#' @author Morgan Kain
#' @export

plot_AOA <- function(env, target_cov, cov_levels) {

  aoa_gg <- env %>% filter(
    Species == cov_levels["Species"]
    , Outbreak_Numeric == cov_levels["Outbreak_Numeric"]
  ) %>% mutate(
    !!target_cov := ifelse(aoa_flag == 0, NA, get(target_cov))
  ) %>% {
    ggplot(., aes(lon, lat)) + 
      geom_tile(aes(fill = get(target_cov))) +
      scale_fill_viridis_b() +
      ggtitle(paste(
        "Covariate = ", target_cov, "; "
        , "Species = ", cov_levels["Species"], "; "
        , "Outbreak Timing = ", cov_levels["Outbreak_Numeric"]
        , sep = ""))
  }
  
  return(
    tibble(
      aoa_plot = aoa_gg %>% list()
    )
  )
  
}

