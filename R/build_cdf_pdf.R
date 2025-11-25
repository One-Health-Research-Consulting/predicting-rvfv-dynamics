#' Using the predictions at each fitted quantile, generate a full smooth cdf and pdf
#'
#'
#' @title build_cdf_pdf

#' @param preds fitted model
#' @param debugging TRUE/FALSE for printout to try and get to the bottom of some errors
#' @return Tibble of fine-grained predictions across full quantiles
#' @author Morgan Kain
#' @export

build_cdf_pdf <- function(preds, debugging) {
  
  ## Range on the logit scale over which to predict quantiles
  new_preds <- seq(0.001, 0.999, by = 0.001) %>% qlogis()
  q <- 1
  this_chunk <- preds$chunk[[1]]
  methods    <- unique(this_chunk$Method)
  
  if (debugging) print(head(this_chunk))

  for (j in seq_along(methods)) {  
    
    ## First part of subsetting down to the specific predictions for fitting cdf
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
    
  ## Grab the predictions across all quantiles for one data point, use y on natural scale, x on logit scale
  dat_to_fit <- preds.t %>% 
    filter(point_id == uni_point_id[i]) %>%
    ungroup() %>%
    dplyr::select(Method, Quantile, Prediction) %>%
    mutate(Quantile = Quantile / 100, Quantile = qlogis(Quantile)) %>%
    rename(x = Prediction, y = Quantile) %>%
    mutate(y = plogis(y)) %>%
    mutate(x = ifelse(is.infinite(x), min(x[!is.infinite(x)]), x))
  
  if (debugging) print(head(dat_to_fit))

  ## First fit with gam, then check for monotonicity, then fall back to scam for the few
   ## that are non-monotonic. scam is not ideal, because it doesn't plateau at 1 like a cdf
   ## should, but is ok for the small number where monotonicity isn't achieved with gam.
   ## Tried lots of things to get all the properties I want and cant figure it out, so going
   ## with this
  
  ## unconstrained fits: quantile (natural scale) ~ proportions (logit scale)
   ## k = 5 pretty reasonable for most patterns, but some where the same value is estimated across
   ## a few different quantiles k = 5 can be too much
  no_fit  <- TRUE
  start_k <- 5
  while(no_fit) {
    try_fit <- try({
      gam(y ~ s(x, k = start_k), family = betar(link = "logit"), data = dat_to_fit)
    }, silent = T)
    while (class(try_fit)[1] == "try-error") {
      start_k <- start_k - 1
      try_fit <- try({
        gam(y ~ s(x, k = start_k), family = betar(link = "logit"), data = dat_to_fit)
      }, silent = T)
      ## Fitting failure
      if (start_k == 0) {no_fit <- FALSE; try_fit <- NA}
    }
    no_fit <- FALSE
  }
  
  unc <- try_fit
  
  ## Make predictions for smooth quantiles across range of proportions on logit scale
  if (!is.na(try_fit)[1]) {
  fv.u  <- predict(unc, data.frame(x = new_preds))
  
  if (any((fv.u - lag(fv.u, 1))[-1] < 0)) {need_scam <- TRUE} else {need_scam <- FALSE}
  
  ## fit with scam
  if (need_scam) {
    
  dat_to_fit %<>% mutate(z = qlogis(pmin(pmax(y, 1e-6), 1-1e-6)))
    
  no_fit  <- TRUE
  start_k <- 5
  while(no_fit) {
    try_fit <- try({
      scam(z ~ s(x, k = start_k, bs = "mpi"), family = gaussian(), data = dat_to_fit)
    }, silent = T)
    while (class(try_fit)[1] == "try-error") {
      start_k <- start_k - 1
      try_fit <- try({
        scam(z ~ s(x, k = start_k, bs = "mpi"), family = gaussian(), data = dat_to_fit)
      }, silent = T)
    if (start_k == 0) {no_fit <- FALSE; try_fit <- NA}
    }
    no_fit <- FALSE
  }
  
  unc <- try_fit
  
  ## Make predictions for smooth quantiles across range of proportions on logit scale
  fv.u  <- predict(unc, data.frame(x = new_preds)) %>% plogis() 
    
  }
  
  ## Get the cdf on natural, natural scale
  newDF <- data.frame(
    Method      = unique(dat_to_fit$Method)
  , point_id    = uni_point_id[i]
  , Prediction  = c(0, new_preds %>% plogis())
  , cdf         = c(0, fv.u %>% plogis())
  ) %>% 
  ## pdf by differences
  mutate(
    lp  = lag(cdf, 1)
  , pdf = cdf - lp
  , pdf = ifelse(is.na(pdf), cdf, pdf)
  ) %>% dplyr::select(-lp)
  } else {
  newDF <- data.frame(
    Method      = unique(dat_to_fit$Method)
  , point_id    = uni_point_id[i]
  , Prediction  = NA
  , cdf         = NA
  , pdf         = NA
  )[-1, ]  
  }
  
  if (debugging) {
    print(q)
    print(head(newDF))
  }
  
  if (q == 1) {
    newDF.f <- newDF
  } else {
    newDF.f <- rbind(newDF.f, newDF)
  }
  
  q <- q + 1
  
    }
  }
  
  return(newDF.f)
  
}
