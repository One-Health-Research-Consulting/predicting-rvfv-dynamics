#' Compare parametric regression lines to predictions from RF and GBM
#'
#'
#' @title plot_distributional_summaries

#' @param dat training data
#' @param preds predictions from fitted model
#' @param par_fit parametric quantile regression fit
#' @param target_quantile Some target quantiles for used in parameteric fit for figure creation
#' @return Figure
#' @author Morgan Kain
#' @export

plot_distributional_summaries <- function(dat, preds, par_fit, target_quantile) {
  
  qname <- paste("Q", paste(target_quantile*100, "%", sep = ""), sep = "")
  
  preds %>%
    filter(Quantile %in% qname) %>% {
      ggplot(., aes(x1, Prediction)) +
        geom_point(
          data = dat %>% mutate(Seroprevalence = plogis(y))
          , aes(x1, Seroprevalence)
          , alpha = 0.3
        ) +
        geom_point(
          aes(colour = Quantile)
          , shape = 2
          , size = 3
        ) +
        geom_vline(
          aes(xintercept = x1)
          , colour = "firebrick3"
          , alpha = 0.1
        ) +
        scale_colour_brewer(palette = "Dark2") +
        geom_line(data = rbind(
          par_fit[[1]] %>% mutate(Quantile = qname[1])
          , par_fit[[2]] %>% mutate(Quantile = qname[2])
        ), aes(x1, predvals, colour = Quantile)) +
        geom_line(
          data = dat %>% mutate(x1r = plyr::round_any(x1, 0.4)) %>% 
            group_by(x1r) %>% summarize(uQ = quantile(plogis(y), 0.80))
          , aes(x1r, uQ)
        ) + 
        facet_wrap(~Method, ncol = 1)
    }
  
}

