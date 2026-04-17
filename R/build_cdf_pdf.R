#' Using the predictions at each fitted quantile, generate a full smooth cdf and pdf
#'
#'
#' @title build_cdf_pdf

#' @param preds fitted model
#' @param fitting_scale identifier to classify fit -- what scale was used in fitting
#' @param smooth_zeros smooth the left tail with TRUE or just add a small eps to all zeros with FALSE
#' @param smoothness_adjust how quickly to decay to 0
#' @param sero_at_zero what value to begin the lowest predicted CDF density at (>0)
#' @param second_sero where to begin the cdf density prediction
#' @param start_k starting k for the gam
#' @param uni_point_id_name name of the column that refers to the unique data points
#' @param debugging TRUE/FALSE for printout to try and get to the bottom of some errors
#' @return Tibble of cdfs across input data
#' @author Morgan Kain
#' @export

build_cdf_pdf <- function(preds, fitting_scale, smooth_zeros, smoothness_adjust
                          , sero_at_zero, second_sero, start_k, uni_point_id_name, debugging) {
  
  ## Range on the logit scale over which to predict quantiles
  new_preds  <- c(sero_at_zero, seq(second_sero, 0.999, by = 0.001)) %>% qlogis()

  this_chunk <- preds$chunk[[1]]

  ## First part of subsetting down to the specific predictions for fitting cdf
  preds.t <- this_chunk %>% 
    filter(Method == "rf") %>%
    group_by(Method, Quantile) %>% 
    mutate(Quantile = sapply(Quantile, FUN = function(x){
      a <- strsplit(x, split = "")[[1]]
      a[c(-1, -length(a))] %>% paste(., collapse = "") 
    }) %>% as.numeric()) %>% 
    ungroup(Quantile)
  
  uni_point_id <- unique(preds.t %>% pull(get(uni_point_id_name)))  
  
  newDF.f      <- purrr::map(1:length(uni_point_id), .f = function(i) {
    
  if (((i / 50) %% 1) == 0) {print(i)}
    
  ## Grab the predictions across all quantiles for one data point, use y on natural scale, x on logit scale
  dat_to_fit <- preds.t %>% 
    filter(!!sym(uni_point_id_name) == uni_point_id[i]) %>%
    ungroup() %>%
    dplyr::select(Method, Quantile, Prediction) %>%
    mutate(Quantile = Quantile / 100) %>%
    rename(x = Prediction, y = Quantile) %>%
    mutate(x = ifelse(is.infinite(x), min(x[!is.infinite(x)]), x))
  
  if (fitting_scale == "prob") {
    if (smooth_zeros) {
     dat_to_fit %<>% arrange(desc(y))
    ## Invent some "sensible" spacing for the lower tail for fitting the CDF on the logit scale
    for (z in 3:nrow(dat_to_fit)) {
     if (dat_to_fit[z, ]$x == 0) {
       if (dat_to_fit[z - 2, ]$x > dat_to_fit[z - 1, ]$x) {
        dat_to_fit[z, ]$x <- dat_to_fit[z - 1, ]$x * ((dat_to_fit[z - 1, ]$x / dat_to_fit[z - 2, ]$x) / smoothness_adjust)
       } else {
        dat_to_fit[z, ]$x <- dat_to_fit[z - 1, ]$x * ((dat_to_fit[z - 2, ]$x / dat_to_fit[z - 1, ]$x) / smoothness_adjust)
       }
     }
    }
  } else {
    dat_to_fit[dat_to_fit$x == 0, ]$x <- 0.0001
  }
    
    ## And deal with the upper tail as well
    dat_to_fit[dat_to_fit$x >= 1, ]$x <- 0.99999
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
  
  predvec    <- new_preds %>% plogis()
  predvec[1] <- 0
  cdfvec     <- fv.u %>% plogis()
  
  ## Get the cdf on natural, natural scale
  newDF <- data.frame(
    Method      = unique(dat_to_fit$Method)
  , point_id    = uni_point_id[i]
  , Prediction  = predvec
  , cdf         = cdfvec
  ) %>% rename(!!uni_point_id_name := point_id) %>%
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
  uncer.t %<>% rename(!!uni_point_id_name := point_id)
  
  } else {
  newDF <- data.frame(
    Method      = unique(dat_to_fit$Method)
  , point_id    = uni_point_id[i]
  , Prediction  = NA
  , cdf         = NA
  , pdf         = NA
  )[-1, ] 
  newDF %<>% rename(!!uni_point_id_name := point_id)
  uncer.t <- data.frame(
    point_id    = uni_point_id[i]
  , uncertainty = NA
  )
  uncer.t %<>% rename(!!uni_point_id_name := point_id)
  }
  
  tibble(
    cdfs   = newDF %>% list()
  , uncert = uncer.t %>% list()
  )
  
  }) %>% bind_rows()
  
  return(newDF.f)
  
}


#' Adjusted function for fitting cdfs for the full-Africa prediction step
#' @title build_cdf_pdf_alt

#' @param preds fitted model
#' @param fitting_scale identifier to classify fit -- what scale was used in fitting
#' @param cdfp tibble that holds the optimal cdf fitting parameters
#' @param uni_point_id_name name of the column that refers to the unique data points
#' @param save_filename1 place to save summarized cdfs
#' @param save_filename2 place to save full cdfs
#' @param debugging TRUE/FALSE for printout to try and get to the bottom of some errors
#' @return path to saved files
#' @author Morgan Kain
#' @export

build_cdf_pdf_alt       <- function(preds, fitting_scale, cdfp, uni_point_id_name, save_filename1, save_filename2, debugging) {
  
  this_chunk <- preds$chunk[[1]]
  
  ## First part of subsetting down to the specific predictions for fitting cdf
  preds.t <- this_chunk %>% 
    group_by(Quantile) %>% 
    mutate(Quantile = sapply(Quantile, FUN = function(x){
      a <- strsplit(x, split = "")[[1]]
      a[c(-1, -length(a))] %>% paste(., collapse = "") 
    }) %>% as.numeric()) %>% 
    ungroup(Quantile)
  
  uni_point_id <- unique(preds.t %>% pull(get(uni_point_id_name)))
  
  newDF.f      <- purrr::map(1:length(uni_point_id), .f = function(i) {
    
    if (((i / 50) %% 1) == 0) {print(i)}
    
    ## Grab the predictions across all quantiles for one data point, use y on natural scale, x on logit scale
    dat_to_fit2 <- preds.t %>% filter(!!sym(uni_point_id_name) == uni_point_id[i]) 
    
    tboot <- dat_to_fit2$bootid[1]
    
    dat_to_fit <- dat_to_fit2 %>%
      ungroup() %>%
      dplyr::select(Quantile, Prediction) %>%
      mutate(Quantile = Quantile / 100) %>%
      rename(x = Prediction, y = Quantile) %>%
      mutate(x = ifelse(is.infinite(x), min(x[!is.infinite(x)]), x))
    
    smooth_zeros      <- cdfp %>% filter(bootid == tboot) %>% pull(smooth_zeros)
    smoothness_adjust <- cdfp %>% filter(bootid == tboot) %>% pull(smoothness_adjust)
    sero_at_zero      <- cdfp %>% filter(bootid == tboot) %>% pull(sero_at_zero)
    second_sero       <- cdfp %>% filter(bootid == tboot) %>% pull(second_sero)
    start_k           <- cdfp %>% filter(bootid == tboot) %>% pull(start_k)
    
    ## Range on the logit scale over which to predict quantiles
    new_preds  <- c(sero_at_zero, seq(second_sero, 0.999, by = 0.001)) %>% qlogis()
    
    if (fitting_scale == "prob") {
      if (smooth_zeros) {
        dat_to_fit %<>% arrange(desc(y))
        ## Invent some "sensible" spacing for the lower tail for fitting the CDF on the logit scale
        for (z in 3:nrow(dat_to_fit)) {
          if (dat_to_fit[z, ]$x == 0) {
            if (dat_to_fit[z - 2, ]$x > dat_to_fit[z - 1, ]$x) {
              dat_to_fit[z, ]$x <- dat_to_fit[z - 1, ]$x * ((dat_to_fit[z - 1, ]$x / dat_to_fit[z - 2, ]$x) / smoothness_adjust)
            } else {
              dat_to_fit[z, ]$x <- dat_to_fit[z - 1, ]$x * ((dat_to_fit[z - 2, ]$x / dat_to_fit[z - 1, ]$x) / smoothness_adjust)
            }
          }
        }
      } else {
        dat_to_fit[dat_to_fit$x == 0, ]$x <- 0.0001
      }
      
      ## And deal with the upper tail as well
      dat_to_fit[dat_to_fit$x >= 1, ]$x <- 0.99999
      dat_to_fit %<>% arrange(y) %>% mutate(x = qlogis(x))
    }
    
    if (debugging) print(head(dat_to_fit))
    
    ## First fit with gam, then check for monotonicity, then fall back to scam for the few
    ## that are non-monotonic. scam is not ideal, because it doesn't plateau at 1 like a cdf
    ## should, but is ok for the small number where monotonicity isn't achieved with gam.
    ## Tried lots of things to get all the properties I want and cant figure it out, so going
    ## with this
    
    ctrl <- mgcv::gam.control(nthreads = 1, ncv.threads = 1)
    
    ## unconstrained fits: quantile (natural scale) ~ proportions (logit scale)
    ## k = 5 pretty reasonable for most patterns, but some where the same value is estimated across
    ## a few different quantiles k = 5 can be too much
    
    no_fit  <- TRUE
    while(no_fit) {
      try_fit <- try({
        scasm(y ~ s(x, bs = "sc", xt = "m+", k = start_k), family = betar(link = "logit"), data = dat_to_fit, control = ctrl, G = NULL)
        # gam(y ~ s(x), family = betar(link = "logit"), data = dat_to_fit, control = ctrl)
      }, silent = T)
      while (class(try_fit)[1] == "try-error") {
        start_k <- start_k - 1
        try_fit <- try({
          scasm(y ~ s(x, bs = "sc", xt = "m+", k = start_k), family = betar(link = "logit"), data = dat_to_fit, control = ctrl, G = NULL)
          # gam(y ~ s(x), family = betar(link = "logit"), data = dat_to_fit, control = ctrl)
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
      
      predvec    <- new_preds %>% plogis()
      predvec[1] <- 0
      cdfvec     <- fv.u %>% plogis()
      
      ## Get the cdf on natural, natural scale
      newDF <- data.frame(
        point_id    = uni_point_id[i]
        , Prediction  = predvec
        , cdf         = cdfvec
      ) %>% rename(!!uni_point_id_name := point_id)
      
      newDF %<>% mutate(Prediction = round(Prediction, 3))
      
      newDF %>% mutate(bootid = tboot, index = dat_to_fit2$index[1], .before = id_by_boot)
      
    } else {
      
      tibble(
        bootid = tboot
        , !!sym(uni_point_id_name) := uni_point_id[i]
        , index = dat_to_fit2$index[1]
        , Prediction = NA, cdf = NA, pdf = NA)
      
    }
    
  }) %>% bind_rows()
  
  ## Do the summaries 
  
  cdf_spots <- c(0.01, 0.05, 0.10, 0.20, 0.25, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 0.95)
  cdf_names <- paste("cdf_", cdf_spots*100, sep = "")
  
  cdf_summaries <- newDF.f %>% 
    group_by(bootid, index, id_by_boot) %>% 
    summarize(
      dist_from_lin_ord_mean = mean(cdf - Prediction)
      , dist_from_lin_ord_max  = max(cdf - Prediction)
    )
  
  cdf_moments <- newDF.f %>% 
    group_by(bootid, index, id_by_boot) %>%
    summarize(cdf_moments = get_cdf_moments(Prediction, cdf)) %>%
    unnest(cdf_moments)
  
  cdf_summaries %<>% left_join(., cdf_moments)
  
  cdf_vals  <- newDF.f %>% 
    filter(Prediction %in% cdf_spots) %>% 
    mutate(Prediction = plyr::mapvalues(Prediction, from = cdf_spots, to = cdf_names)) %>% 
    pivot_wider(names_from = Prediction, values_from = cdf) %>% 
    left_join(., cdf_summaries)
  
  ## save the summaries
  write_parquet(cdf_vals, save_filename1, compression = "gzip", compression_level = 5)
  
  ## create the whole cdf 
  newDF.f2 <- newDF.f %>% 
    dplyr::select(-id_by_boot) %>% 
    pivot_wider(names_from = bootid, values_from = cdf)
  
  ## save the whole pdf
  write_parquet(newDF.f2, save_filename2, compression = "gzip", compression_level = 5)
  
  return(
    c(
      summarized_predictions = save_filename1
      , full_cdfs              = save_filename2
    )
  )
  
}


#' What is called from seroprevalence_targets.R to run build_cdf_pdf internally 
#' @title build_cdf_pdf_wrapper
#' @param preds target prepared_predictions_evaluation
#' @return see build_cdf_pdf
#' @author Morgan Kain
#' @export

build_cdf_pdf_wrapper <- function(preds, ...) {
  
  cdf_pars <- list(...)
  
  all_cdf_pdf <- build_cdf_pdf(
      preds             = preds %>% dplyr::select(chunk)
    , fitting_scale     = cdf_pars$fitting_scale
    , smooth_zeros      = preds$smooth_zeros
    , smoothness_adjust = preds$smoothness_adjust
    , sero_at_zero      = preds$sero_at_zero
    , second_sero       = preds$second_sero
    , start_k           = preds$start_k
    , uni_point_id_name = cdf_pars$uni_point_id_name
    , debugging         = cdf_pars$debugging
  ) %>% mutate(bootid = preds$bootid, .before = 1)
  
}
