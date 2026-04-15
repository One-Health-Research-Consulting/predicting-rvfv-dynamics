#' Series of functions that are needed to make the full-Africa predictions
#' across multiple steps instead of all in one step using out_of_data_est_wrapper

## Functions for step one
predict_model_all_A         <- function(fitted_model_tib, xy_piece, predict_data, outpath, overwrite) {
  
  predict_data <- predict_data[[1]]
  
  ## Set filenames
  save_filename <- paste(
      outpath
    , "boot_"
    , xy_piece$bootid
    , "_chunk_"
    ,  xy_piece$chunksval
    , ".parquet"
    , sep = "")
  
  ## Check if saved file exists and not overwrite
  if (file.exists(save_filename) & !overwrite) {
    message("file already exists and can be loaded, skipping processing")
    return(save_filename)
  }
  
  ## Add in irrelevant id cols if missing to "master" data
  if ("block_id" %notin% names(predict_data)) { predict_data  %<>% mutate(block_id = NA) }
  if ("lon" %notin% names(predict_data)) { predict_data  %<>% mutate(lon = NA) }
  if ("lat" %notin% names(predict_data)) { predict_data  %<>% mutate(lat = NA) }
  
  all_preds <- purrr::map(1:nrow(fitted_model_tib), .f = function(j) {
    
    ## Read in this model fit
    modfit        <- readRDS(fitted_model_tib$mod_path[j])
    modd          <- modfit$full_fitted_workflow[[1]]
    quantile.t    <- modfit$quantile
    quantile_name <- paste("Q", paste(quantile.t*100, "%", sep = ""), sep = "")
    
    ## Prepare to predict on the new data with the model recipe extracted from the 
    ## full model fitted workflow
    rec_prep <- extract_recipe(modd) 
    x_new    <- bake(rec_prep, new_data = predict_data)
    eng      <- extract_fit_engine(modd)  ## Get the ranger engine
    pred_q   <- predict(eng, data = x_new, type = "quantiles", quantiles = quantile.t, num.threads = 1) ## Call ranger directly for quantiles
    
    cleanedvals <- tibble(
      bootid     = fitted_model_tib$bootid[1]
    , Prediction = pred_q$predictions[, 1]
    ) %>% bind_cols(predict_data %>% dplyr::select(point_id, index, Species_weight), .) %>%
      group_by(index) %>%
      mutate(Prediction_S = weighted.mean(Prediction, Species_weight), .after = Prediction) %>%
      group_by(index) %>%
      dplyr::slice(1) %>%
      ungroup() %>%
      dplyr::select(Prediction_S) %>%
      rename(!!quantile_name := Prediction_S)
    
    cleanedvals
    
  })
  
  all_preds %<>% bind_cols()
  
  all_preds %<>% 
    mutate(bootid = fitted_model_tib$bootid[1], .before = 1) %>%
    bind_cols(predict_data %>% group_by(index) %>% dplyr::slice(1) %>% ungroup() %>% dplyr::select(point_id, index), .)
  
  write_parquet(all_preds, save_filename, compression = "gzip", compression_level = 5)
  
  return(save_filename)
  
}
out_of_data_est_wrapper_alt <- function(xy_piece, xy_chunked, mod_preds, outpath, overwrite) {
  
  xy_row    <- xy_piece$chunksval
  boot_mods <- (mod_preds %>% filter(bootid == xy_piece$bootid) %>% pull(fitted_models))[[1]]
  
  predpath <- predict_model_all_A(
        fitted_model_tib = boot_mods
      , xy_piece         = xy_piece
      , predict_data     = xy_chunked %>% filter(chunk_id == xy_row) %>% pull(chunk)
      , outpath          = outpath
      , overwrite        = overwrite
    )
    
  
  return(predpath)
  
}

## Functions for step two
predict_model_all_B     <- function(preds_tib, cdf_params, fitting_scale, outpath1, outpath2, overwrite) {
  
  preds_tib <- preds_tib[[1]]
  
  ## Set filenames
  save_filename1 <- paste(
      outpath1
    , "bootid_"
    , preds_tib$bootid[1]
    , "_chunk_"
    , preds_tib$chunk_up[1]
    , ".parquet"
    , sep = "")
  
  save_filename2 <- paste(
      outpath2
    , "bootid_"
    , preds_tib$bootid[1]
    , "_chunk_"
    , preds_tib$chunk_up[1]
    , ".parquet"
    , sep = "")
  
  ## Check if saved file exists and not overwrite
  if (file.exists(save_filename1) & !overwrite) {
    message("file already exists and can be loaded, skipping processing")
    return(c(summarized_predictions = save_filename1, full_cdfs = save_filename2))
  }
  
  cdfp <- cdf_params %>% unnest(cdf_params)
  
  preds_tib %<>% dplyr::select(-chunk_up) %>% 
    pivot_longer(-c(point_id, raw_id, index, bootid), names_to = "Quantile", values_to = "Prediction") %>%
    mutate(id_by_boot = interaction(index, bootid, sep = "-"))
  
  map_cdfs   <- build_cdf_pdf_alt(
      preds             = tibble(chunk = preds_tib %>% list())
    , fitting_scale     = fitting_scale
    , cdfp              = cdfp
    , uni_point_id_name = "id_by_boot"
    , save_filename1    = save_filename1
    , save_filename2    = save_filename2
    , debugging         = FALSE)
  
  return(map_cdfs)
  
}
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

## Other helpers used
predict_map_quants      <- function(fitted_model_tib, predict_data, outpath, overwrite) {
  
  ## Set filenames
  save_filename <- paste(
    outpath
    , "boot_"
    , fitted_model_tib$bootid
    , "_chunk_"
    , predict_data$chunk_id
    , ".parquet"
    , sep = "")
  
  ## Check if saved file exists and not overwrite
  if (file.exists(save_filename) & !overwrite) {
    message("file already exists and can be loaded, skipping processing")
    return(save_filename)
  }
  
  model_fits <- fitted_model_tib$fitted_models[[1]]
  pred_data  <- predict_data$chunk[[1]]
  
  ## Add in irrelevant id cols if missing to "master" data
  if ("block_id" %notin% names(pred_data)) { pred_data  %<>% mutate(block_id = NA) }
  if ("lon" %notin% names(pred_data)) { pred_data  %<>% mutate(lon = NA) }
  if ("lat" %notin% names(pred_data)) { pred_data  %<>% mutate(lat = NA) }
  
  all_preds <- purrr::map(1:nrow(model_fits), .f = function(j) {
    
    print(j)
    
    ## Read in this model fit
    modfit        <- readRDS(model_fits$mod_path[j])
    modd          <- modfit$full_fitted_workflow[[1]]
    quantile.t    <- modfit$quantile
    quantile_name <- paste("Q", paste(quantile.t*100, "%", sep = ""), sep = "")
    
    ## Prepare to predict on the new data with the model recipe extracted from the 
    ## full model fitted workflow
    rec_prep <- extract_recipe(modd) 
    x_new    <- bake(rec_prep, new_data = pred_data)
    eng      <- extract_fit_engine(modd)  ## Get the ranger engine
    pred_q   <- predict(eng, data = x_new, type = "quantiles", quantiles = quantile.t, num.threads = 1) ## Call ranger directly for quantiles
    
    cleanedvals <- tibble(
      bootid     = fitted_model_tib$bootid[1]
      , Prediction = pred_q$predictions[, 1]
    ) %>% bind_cols(pred_data %>% dplyr::select(point_id, index, Species_weight), .) %>%
      group_by(index) %>%
      mutate(Prediction_S = weighted.mean(Prediction, Species_weight), .after = Prediction) %>%
      group_by(index) %>%
      dplyr::slice(1) %>%
      ungroup() %>%
      dplyr::select(Prediction_S) %>%
      rename(!!quantile_name := Prediction_S)
    
    cleanedvals
    
  })
  
  all_preds %<>% bind_cols()
  
  all_preds %<>% 
    mutate(bootid = fitted_model_tib$bootid, .before = 1) %>%
    bind_cols(pred_data %>% group_by(index) %>% dplyr::slice(1) %>% ungroup() %>% dplyr::select(point_id, index), .)
  
  write_parquet(all_preds, save_filename, compression = "gzip", compression_level = 5)
  
  return(save_filename)
  
}
