#' Using the predictions at each fitted quantile, generate a full smooth cdf and pdf
#'
#'
#' @title build_cdf_pdf

#' @param preds fitted model
#' @param fitting_scale identifier to classify fit -- what scale was used in fitting
#' @param debugging TRUE/FALSE for printout to try and get to the bottom of some errors
#' @return Tibble of fine-grained predictions across full quantiles
#' @author Morgan Kain
#' @export

build_cdf_pdf <- function(preds, fitting_scale, debugging) {
  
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
        a <- strsplit(x, split = "")[[1]]
        a[c(-1, -length(a))] %>% paste(., collapse = "") 
      }) %>% as.numeric()) %>% 
      ungroup(Quantile)
    
    uni_point_id <- unique(preds.t$point_id)
    
  for (i in 1:length(uni_point_id)) {
    
  ## Grab the predictions across all quantiles for one data point, use y on natural scale, x on logit scale
  dat_to_fit <- preds.t %>% 
    filter(point_id == uni_point_id[i]) %>%
    ungroup() %>%
    dplyr::select(Method, Quantile, Prediction) %>%
    mutate(Quantile = Quantile / 100) %>%
    rename(x = Prediction, y = Quantile) %>%
    mutate(x = ifelse(is.infinite(x), min(x[!is.infinite(x)]), x))
  
  if (fitting_scale == "prob") {
     dat_to_fit %<>% arrange(desc(y))
    ## Invent some "sensible" spacing for the lower tail for fitting the CDF on the logit scale
    for (z in 3:nrow(dat_to_fit)) {
     if (dat_to_fit[z, ]$x == 0) {
       dat_to_fit[z, ]$x <- dat_to_fit[z - 1, ]$x * (dat_to_fit[z - 1, ]$x / dat_to_fit[z - 2, ]$x)
     }
    }
    dat_to_fit %<>% mutate(x = ifelse(x == 1, 0.999, x))
    dat_to_fit %<>% arrange(y) %>% mutate(x = qlogis(x))
  }
  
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
  start_k <- 10
  while(no_fit) {
    try_fit <- try({
      scasm(y ~ s(x, bs = "sc", xt = "m+", k = start_k), family = betar(link = "logit"), data = dat_to_fit)
    }, silent = T)
    while (class(try_fit)[1] == "try-error") {
      start_k <- start_k - 1
      try_fit <- try({
        scasm(y ~ s(x, bs = "sc", xt = "m+", k = start_k), family = betar(link = "logit"), data = dat_to_fit)
      }, silent = T)
      ## Fitting failure
      if (start_k == 0) {no_fit <- FALSE; try_fit <- NA}
    }
    no_fit <- FALSE
  }
  
  unc <- try_fit
  
  ## Make predictions for smooth quantiles across range of proportions on logit scale
  if (!is.na(try_fit)[1]) {
    
  fv.all  <- predict(unc, data.frame(x = new_preds), se.fit = TRUE)
  fv.u    <- fv.all$fit
  fv.e    <- sqrt(mean(fv.all$se.fit^2))
  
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
  
  uncer.t <- data.frame(
    point_id    = uni_point_id[i]
  , uncertainty = fv.e
  )
  
  } else {
  newDF <- data.frame(
    Method      = unique(dat_to_fit$Method)
  , point_id    = uni_point_id[i]
  , Prediction  = NA
  , cdf         = NA
  , pdf         = NA
  )[-1, ] 
  uncer.t <- data.frame(
    point_id    = uni_point_id[i]
  , uncertainty = NA
  )
  }
  
  if (debugging) {
    print(q)
    print(head(newDF))
  }
  
  if (q == 1) {
    newDF.f <- newDF
    uncer.f <- uncer.t
  } else {
    newDF.f <- rbind(newDF.f, newDF)
    uncer.f <- rbind(uncer.f, uncer.t)
  }
  
  q <- q + 1
  
    }
  }
  
  return(
    tibble(
      cdfs        = newDF.f %>% list()
    , uncertainty = uncer.f %>% list()
    )
  )
  
}
