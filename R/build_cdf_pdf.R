#' Using the predictions at each fitted quantile, generate a full smooth cdf and pdf
#'
#'
#' @title build_cdf_pdf

#' @param preds fitted model
#' @return Tibble of fine-grained predictions across full quantiles
#' @author Morgan Kain
#' @export

build_cdf_pdf <- function(preds) {
  
  new_preds <- seq(0.001, 0.999, by = 0.001) %>% qlogis()
  p <- 1
  this_chunk <- preds$chunk[[1]]
  methods    <- unique(this_chunk$Method)

  for (j in seq_along(methods)) {  
    
    preds.t <- this_chunk %>% 
      filter(Method == methods[j]) %>%
      group_by(Method, Quantile) %>% 
      mutate(Quantile = sapply(Quantile, FUN = function(x){
        strsplit(x, split = "")[[1]][c(2, 3)] %>% paste(., collapse = "") 
      }) %>% as.numeric()) %>% 
      ungroup(Quantile) %>%
      mutate(Prediction = qlogis(Prediction)) 
    
    uni_point_id <- unique(preds.t$point_id)
    
  for (i in 1:length(uni_point_id)) {
    
  dat_to_fit <- preds.t %>% 
    filter(point_id == uni_point_id[i]) %>%
    ungroup() %>%
    dplyr::select(Method, Quantile, Prediction) %>%
    mutate(Quantile = Quantile / 100, Quantile = qlogis(Quantile)) %>%
    rename(x = Prediction, y = Quantile) %>%
    mutate(y = plogis(y))

  ## unconstrained fits
  unc  <- gam(y ~ s(x, k = 5), family = betar(link = "logit"), data = dat_to_fit)

  ## get predictions
  fv.u  <- predict(unc, data.frame(x = new_preds))
  
  newDF <- data.frame(
    Method      = unique(dat_to_fit$Method)
  , point_id    = uni_point_id[i]
  , Prediction  = c(0, new_preds %>% plogis())
  , cdf         = c(0, fv.u %>% plogis())
  ) %>% 
  mutate(
    lp  = lag(cdf, 1)
  , pdf = cdf - lp
  , pdf = ifelse(is.na(pdf), cdf, pdf)
  ) %>% dplyr::select(-lp)
  
  if (p == 1) {
    newDF.f <- newDF
  } else {
    newDF.f <- rbind(newDF.f, newDF)
  }
  
  p <- p + 1
  
    }
  }
  
  return(newDF.f)
  
}
