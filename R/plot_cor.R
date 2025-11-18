#' Plot predictions at two different quantiles for a given set of covariates
#'
#'
#' @title plot_cor

#' @param preds predictions from fitted model
#' @param target_cov covariates of interest
#' @param target_quantile Two target quantiles to compare
#' @return Figure
#' @author Morgan Kain
#' @export

plot_cor <- function(preds, target_cov, target_quantile) {
  
  qname <- paste("Q", paste(target_quantile*100, "%", sep = ""), sep = "")
  
  corrplot <- preds %>% 
    filter(Quantile %in% qname) %>% 
    dplyr::select(Method, all_of(target_cov), Quantile, Prediction) %>% 
    pivot_longer(-c(Method, Quantile, Prediction), names_to = "Covariate") %>% {
      ggplot(., aes(value, Prediction)) + 
        geom_jitter(aes(colour = Method, shape = Quantile), alpha = 0.3) +
        scale_colour_brewer(
          palette = "Dark2"
          , name    = "Modeling Method"
        ) +
        xlab("Covariate value") +
        ylab("Prediction") +
        facet_wrap(~Covariate, ncol = 1) +
        theme(strip.text.x = element_text(size = 10))
    }
  
  return(
    tibble(
      corrplot = corrplot %>% list()
    )
  )
  
}
