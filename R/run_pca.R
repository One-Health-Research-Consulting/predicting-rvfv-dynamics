#' Collapse the full set of predicted quantiles via PCA instead of going through 
#' the creation of the CDF
#'
#'
#' @title run_pca

#' @param quants all of the quantiles
#' @return Tibble of PC weightings
#' @author Morgan Kain
#' @export

run_pca <- function(quants) {
  
all_pcas <- purrr::map(c("separated", "summarized"), .f = function(type) {
    
    ## Pull together the full set
    quants <- quants %>% 
      filter(est_type == type) %>% 
      pull(all_quantiles) %>%
      do.call("rbind", .)
    
    ## Extract the matrix of just the quantiles
    Q_prob <- quants %>% dplyr::select(contains("%")) %>% as.matrix()
    
    ## Clamp probabilities to avoid trying to transform 0 or 1. Shouldn't ever
    ## actually occur given how the predictions are made, but best be safe
    Q_prob <- pmin(pmax(Q_prob, 1e-5), 1 - 1e-5) %>%
      ## and logit transform
      plogis()
    
    ## Most will already be monotonic increasing, but there may be some wiggles,
    ## so smooth those out to force monotonicity
    Q_mono <- t(apply(Q_prob, 1, cummax))
    
    ## Scale and center and then run PCA
    Q_centered <- scale(Q_mono, center = TRUE, scale = FALSE)
    pca_fit    <- prcomp(Q_centered, center = FALSE, scale. = FALSE)
    
    ## Extract the PC weightings and generate descriptive statistics
    if (type == "separated") {
      scores <- as_tibble(pca_fit$x) %>% bind_cols(quants %>% dplyr::select(Method, point_id, index))
    } else {
      scores <- as_tibble(pca_fit$x) %>% bind_cols(quants %>% dplyr::select(Method, index))
    }
  
    tibble(scores = scores %>% list())
    
  })
  
  bind_rows(all_pcas) %>% mutate(est_type = c("separated", "summarized"), .before = 1)
  
}
