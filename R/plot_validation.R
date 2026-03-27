#' Series of validation figures
#'
#'
#' @title plot_validation

#' @param prepped_preds summarized predictions with cases (see target prep_preds_for_validation)
#' @return tibble of ggplots
#' @author Morgan Kain
#' @export 

plot_validation <- function(prepped_preds) {
  
  preds   <- prepped_preds$preds[[1]]
  preds2  <- prepped_preds$preds2[[1]]
  cases   <- prepped_preds$cases[[1]]
  cases_a <- prepped_preds$cases_a[[1]]
  df_hex  <- prepped_preds$df_hex[[1]]
  human_sero <- prepped_preds$human_sero1[[1]]
  
  ## Various validation figures
  
  gg.meanvar <- preds %>% {
    ggplot(., aes(cdf_mean, cdf_var)) + 
      geom_point(aes(colour = var_mean_r), alpha = 0.1) +
      scale_colour_viridis_c(name = "Variance to
Mean Ratio") +
      xlab("CDF Mean") + 
      ylab("CDF Variance") 
  }
  
  gg.contour_with_cases <- preds %>% {
    ggplot(., aes(cdf_mean, cdf_var)) +
      geom_density_2d_filled(alpha = 0.8) +
      geom_density_2d(linewidth = 0.25, colour = "black") +
      xlab("CDF Mean") +
      ylab("CDF Variance") +
      geom_point(
        data = df_hex %>% filter(!is.na(cases))
      , aes(size = cases)
      , shape = 17, colour = "firebrick3") +
      geom_point(
        data = df_hex %>% filter(!is.na(total_animal_cases))
      , aes(size = total_animal_cases)
      , shape = 0) +
      scale_x_continuous(limits = c(0, 0.33)) +
      scale_y_continuous(limits = c(0, 0.085))
  }
  
  gg.map_with_cases <- preds %>% {
    ggplot(., aes(x, y)) + 
      geom_point(aes(colour = cdf_mean)) +
      scale_colour_viridis_c(name = "CDF Mean") +
      geom_point(
        data = cases, aes(x, y), pointsize = 3, shape = 17, colour = "firebrick3"
      , alpha = 0.5
      ) +
      xlab("Longitude") +
      ylab("Latitude")
  }
  
  gg.map_with_cases_a <- preds %>% {
    ggplot(., aes(x, y)) + 
      geom_point(aes(colour = cdf_mean)) +
      scale_colour_viridis_c(name = "CDF Mean") +
      geom_point(
        data = cases_a, aes(x, y)
      , pointsize = 3, shape = 17, colour = "firebrick3"
      , alpha = 0.5
      ) +
      xlab("Longitude") +
      ylab("Latitude")
  }
  
  gg.map_with_sero <- preds %>% {
    ggplot(., aes(x, y)) + 
      geom_point(aes(colour = cdf_mean)) +
      scale_colour_viridis_c(name = "CDF Mean") +
      geom_point(
        data = human_sero, aes(x, y, size = avg_sero)
        , shape = 17, colour = "firebrick3"
        , alpha = 0.5
      ) +
      xlab("Longitude") +
      ylab("Latitude")
  }
  
  gg.contour_with_sero <- preds %>% {
    ggplot(., aes(cdf_mean, cdf_var)) +
      geom_density_2d_filled(alpha = 0.8) +
      geom_density_2d(linewidth = 0.25, colour = "black") +
      xlab("CDF Mean") +
      ylab("CDF Variance") +
      geom_point(
        data = df_hex %>% filter(!is.na(average_human_sero))
        , aes(size = average_human_sero)
        , shape = 17, colour = "firebrick3") +
      scale_x_continuous(limits = c(0, 0.33)) +
      scale_y_continuous(limits = c(0, 0.085))
  }
  
  return(
    tibble(
      gg.meanvar            = gg.meanvar %>% list()
    , gg.contour_with_cases = gg.contour_with_cases %>% list()
    , gg.map_with_cases     = gg.map_with_cases %>% list()
    , gg.map_with_cases_a   = gg.map_with_cases_a %>% list()
    , gg.map_with_sero      = gg.map_with_sero %>% list()
    , gg.contour_with_sero  = gg.contour_with_sero %>% list()
    )
  )
  
  }
