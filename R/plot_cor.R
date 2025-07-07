#' Plot correlation between two different predicted quantiles for a given covariate
#'
#'
#' @title plot_cor

#' @param dat simulated data
#' @param preds predictions from fitted model
#' @param target_cov covariate of interest
#' @param target_quantile Two target quantiles to compare
#' @return Figure
#' @author Morgan Kain
#' @export

plot_cor <- function(dat, preds, target_cov, target_quantile) {
  
  qname <- paste("Q", paste(target_quantile*100, "%", sep = ""), sep = "")
  
  preds %>% 
    left_join(dat) %>%
    mutate(epi = as.factor(epi)) %>% {
      ggplot(., aes(get(qname[1]), get(qname[2]))) + 
        geom_point(aes(colour = epi, size = get(target_cov)), alpha = 0.3) +
        scale_colour_brewer(
          palette = "Set1"
        , name    = "Regime"
        , labels  = c("Hyperendemic", "Epidemic")
        ) +
        xlab("Predicted Median") +
        ylab("Predicted Upper Quantile") + 
        facet_wrap(~Method)
    }
  
}
