#' Plot correlation between two different predicted quantiles for a given covariate
#'
#'
#' @title plot_cor

#' @param preds predictions from fitted model
#' @param target_cov covariate of interest
#' @param target_quantile Two target quantiles to compare
#' @return Figure
#' @author Morgan Kain
#' @export

plot_cor <- function(preds, target_cov, target_quantile) {
  
  qname <- paste("Q", paste(target_quantile*100, "%", sep = ""), sep = "")
  
  preds %>% 
    filter(Quantile %in% qname, has_rift == 1) %>% 
    dplyr::select(Method, all_of(target_cov), Quantile, epi, Prediction) %>% 
    pivot_wider(values_from = Prediction, names_from = Quantile) %>% 
    mutate(epi = as.factor(epi)) %>% {
      ggplot(., aes(get(qname[1]), get(qname[2]))) + 
        geom_point(aes(colour = epi, size = get(target_cov)), alpha = 0.3) +
        scale_colour_brewer(
          palette = "Set1"
          , name    = "Regime"
          , labels  = c("Hyperendemic", "Epidemic")
        ) +
        scale_size_continuous(name = target_cov) +
        xlab("Predicted Lower Quantile") +
        ylab("Predicted Upper Quantile") + 
        ggtitle(paste("Quantiles = ", qname[1], "vs", qname[2])) +
        facet_wrap(~Method)
    }
  
}
