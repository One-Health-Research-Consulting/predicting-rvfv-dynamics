#' Plot map of predictions
#'
#'
#' @title plot_map

#' @param preds predicted distance of cdfs to the cdf clusters from the fitted dataset
#' @return Figure
#' @author Morgan Kain
#' @export

plot_map <- function(preds) {
  
  preds %>% ungroup() %>% mutate(
    cluster   = as.factor(cluster)
  , sing_dist = plogis((sing_dist - 0.5) * 5)
  ) %>% {
    ggplot(., aes(x_coord, y_coord, fill = cluster)) + 
      geom_tile(aes(alpha = sing_dist)) +
      scale_fill_brewer(
        palette = "Dark2", name = "Regime"
     , labels = c("Little RVF", "Endemic", "Epidemic")
     ) +
      scale_alpha_continuous(name = "Scaled
Confidence") +
      coord_fixed() +
      theme_minimal() +
      facet_wrap(~Method)
  }
  
}

