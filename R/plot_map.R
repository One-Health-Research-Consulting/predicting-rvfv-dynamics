#' Plot map of predictions
#'
#'
#' @title plot_map

#' @param preds predicted distance of cdfs to the cdf clusters from the fitted dataset
#' @param aoa Area of applicability envelope
#' @param dat Data used to fit the model
#' @return Figure
#' @author Morgan Kain
#' @export

plot_map <- function(preds, aoa, dat) {
  
  preds %<>% left_join(
    .
  , aoa %>% dplyr::select(point_id, Method, aoa_flag)
  )
  
  preds %>% ungroup() %>% mutate(
    cluster   = as.factor(cluster)
  , sing_dist = plogis((sing_dist - 0.5) * 5)
  ) %>% mutate(
    sing_dist = ifelse(aoa_flag == 0, 0, sing_dist)
  ) %>% {
    ggplot(., aes(x_coord, y_coord, fill = cluster)) + 
      geom_tile(aes(alpha = sing_dist)) +
      scale_fill_brewer(
       palette = "Dark2", name = "Regime"
     , labels = c("Little RVF", "Endemic", "Epidemic")
     ) +
      scale_alpha_continuous(name = "Scaled
Confidence") +
      geom_point(
        data = dat, aes(x = x_coord, y = y_coord, fill = NULL)
      , size = 1, alpha = 0.2
      ) +
      coord_fixed() +
      theme_minimal() +
      facet_wrap(~Method)
  }
  
}

