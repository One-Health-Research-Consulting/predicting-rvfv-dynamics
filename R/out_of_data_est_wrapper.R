#' Wrapper to classify the predicted cdf shapes for grid cells without y data
#'
#'
#' @title out_of_data_est_wrapper

#' @param preds Relative to the above function, contains all of the arguments through fitting scale
#' @param predict_data covaraites sets from outside of the main data for true out of sample prediction (without validation)
#' @param fitting_scale fitting_scale
#' @return Tibble of fine-grained predictions across full quantiles
#' @author Morgan Kain
#' @export

out_of_data_est_wrapper     <- function(preds, predict_data, fitting_scale) {
  
  model_fits <- preds$fitted_models[[1]]
  
  ## First build the predictions
  prepared_predictions <- purrr::map(1:nrow(model_fits), .f = function(i) {
    tfit        <- list(model_fits[i, ])
    names(tfit) <- preds$bootid
    tp          <- predict_model(fitted_model_tib = tfit, predict_data = predict_data$chunk[[1]])
    tp
  }) %>% bind_rows() 
  
  ## Next do the weighting of the quantiles based on species abundance
  prepared_predictions %<>% 
    group_by(index, Quantile) %>% 
    mutate(Prediction_S = weighted.mean(Prediction, Species_weight), .after = Prediction) %>%
    filter(Species == unique(Species)[1]) %>% 
    ungroup() %>%
    mutate(Species = "All", Species_weight = 1)
  
  ## Recording all quantiles
  all_quants    <- prepared_predictions %>% dplyr::select(Method, point_id, index, Quantile, Prediction) 
  
  quants_tibble <- tibble(all_quantiles = c(all_quants %>% pivot_wider(values_from = Prediction, names_from = Quantile) %>% list()))
  
  ## cdf_params for this boot
  cdfp <- preds$cdf_params[[1]]
  
  ## Then calculate the cdfs for all of these points
  map_cdfs   <- build_cdf_pdf(
      preds             = tibble(chunk = prepared_predictions %>% list())
    , fitting_scale     = fitting_scale
    , smooth_zeros      = cdfp$smooth_zeros
    , smoothness_adjust = cdfp$smoothness_adjust
    , sero_at_zero      = cdfp$sero_at_zero
    , second_sero       = cdfp$second_sero
    , start_k           = cdfp$start_k
    , uni_point_id_name = "index"
    , debugging         = FALSE)
  
  cdfs        <- map_cdfs$cdfs %>% bind_rows()
  uncertainty <- map_cdfs$uncert %>% bind_rows()
  
  ## Extract the empirical cdf summaries
  cdfmat      <- preds$cdfmat[[1]]
  pred_clusts <- preds$clusters[[1]]
  proto       <- preds$proto[[1]]
  seps        <- preds$seps[[1]]
  
  uni_id     <- unique(cdfs$index)

  all_cdf_info <- purrr::map(seq_along(uni_id), .f = function(i) {
      
      tcdf         <- cdfs %>% filter(index == uni_id[i])
      these_quants <- quants_tibble$all_quantiles[[1]] %>% filter(index == uni_id[i]) %>%
        dplyr::select(-Method, -point_id, -index)
      uncer.t      <- uncertainty %>% filter(index == uni_id[i])
      
      ## Compare this cdf to all of the cdfs of the data
      all_cumu_dist <- apply(cdfmat, 1, FUN = function(x) sum(x - tcdf$cdf))
      all_cumu_dist <- tibble(
        index     = uni_id[i]
      , raw_id    = pred_clusts$raw_id
      , dat_clust = pred_clusts$predicted_cluster
      , dist      = all_cumu_dist 
      ) %>% group_by(index, dat_clust) %>%
        summarize(
          lwrn = quantile(dist, 0.200)
        , mid  = quantile(dist, 0.500)
        , uprn = quantile(dist, 0.800)
        )
      
      ## Then compare the distances between these cdfs and the established 
      ## clustered cdfs from the fitted data set
      cdfs_for_comparison <- rbind(proto, seps)
      
      tcomp.f <- purrr::map(1:nrow(cdfs_for_comparison), .f = function(k) {
        cbind(
          cdfs_for_comparison[k, ]
          , data.frame(
            pred_dist = wasserstein_l2(
              f1 = tcdf %>% pull(cdf)
              , f2 = cdfmat[which(dimnames(cdfmat)[[1]] == cdfs_for_comparison[k, ]$raw_id), ]
              , dx = 0.001
            )))
      }) %>% bind_rows()
      
      tcomp.f %<>% 
      group_by(type) %>% 
      mutate(
        min_dist  = min(pred_dist)
      , sing_dist = mean(pred_dist[pred_dist != min(min_dist)]) - min_dist
      ) %>% filter(pred_dist == min(pred_dist)) %>% 
        arrange(desc(sing_dist))
      
      tcomp.f %<>% mutate(index = uni_id[i], .before = 1)
      
      tcdf %<>% mutate(Prediction = round(Prediction, 3))
      dist_from_lin_ord_mean <- (tcdf$cdf - tcdf$Prediction) %>% mean()
      dist_from_lin_ord_max  <- (tcdf$cdf - tcdf$Prediction) %>% max()
      
      cdf_moments            <- get_cdf_moments(tcdf$Prediction, tcdf$cdf)
      
      tcomp.l <- tcomp.f %>% split_tibble(., "type")
      
      tcomp.f <- purrr::pmap(.l = list(tcomp.l, names(tcomp.l)), .f = function(aa, bb) {
        aa %>% nest(!!bb := -index) %>% dplyr::select(-index)
      }) %>% bind_cols() %>% mutate(index = uni_id[i], .before = 1)
        
      ## Pull all of the summaries of the CDF together
      tcomp.f.f <- tcomp.f %>% mutate(
          dist_from_lin_mean = dist_from_lin_ord_mean
        , dist_from_lin_max  = dist_from_lin_ord_max
        ## Seroprevalence values at different CDF values
      ) %>% left_join(
        .
      , tibble(
          index  = uni_id[i]
        , sero_x = tibble(
          sero_1             = tcdf %>% filter(cdf >= 0.01) %>% dplyr::slice(1) %>% pull(Prediction)
        , sero_5             = tcdf %>% filter(cdf >= 0.05) %>% dplyr::slice(1) %>% pull(Prediction)
        , sero_10            = tcdf %>% filter(cdf >= 0.10) %>% dplyr::slice(1) %>% pull(Prediction)
        , sero_25            = tcdf %>% filter(cdf >= 0.25) %>% dplyr::slice(1) %>% pull(Prediction)
        , sero_50            = tcdf %>% filter(cdf >= 0.50) %>% dplyr::slice(1) %>% pull(Prediction)
        , sero_80            = tcdf %>% filter(cdf >= 0.80) %>% dplyr::slice(1) %>% pull(Prediction)
        , sero_90            = tcdf %>% filter(cdf >= 0.90) %>% dplyr::slice(1) %>% pull(Prediction)
        , sero_95            = tcdf %>% filter(cdf >= 0.95) %>% dplyr::slice(1) %>% pull(Prediction)
      ) %>% list()
      ## CDF Density at various seroprevalence values
      )) %>% left_join(
        .
        , tibble(
          index  = uni_id[i]
          , cdf_x = tibble(
              cdf_1              = tcdf %>% filter(Prediction == 0.01) %>% pull(cdf)
            , cdf_5              = tcdf %>% filter(Prediction == 0.05) %>% pull(cdf)
            , cdf_10             = tcdf %>% filter(Prediction == 0.10) %>% pull(cdf)
            , cdf_25             = tcdf %>% filter(Prediction == 0.25) %>% pull(cdf)
            , cdf_50             = tcdf %>% filter(Prediction == 0.50) %>% pull(cdf)
            , cdf_60             = tcdf %>% filter(Prediction == 0.60) %>% pull(cdf)
            , cdf_70             = tcdf %>% filter(Prediction == 0.70) %>% pull(cdf)
            , cdf_80             = tcdf %>% filter(Prediction == 0.80) %>% pull(cdf)
            , cdf_90             = tcdf %>% filter(Prediction == 0.90) %>% pull(cdf)
            , cdf_95             = tcdf %>% filter(Prediction == 0.95) %>% pull(cdf)
          ) %>% list()
        )) %>% left_join(
          .
          , tibble(index  = uni_id[i], cdf_moments = tibble(cdf_moments) %>% list())) %>%
        left_join(
          .
        , tibble(index  = uni_id[i], all_cumu_dist = tibble(all_cumu_dist %>% ungroup() %>% dplyr::select(-index)) %>% list())
        ) %>% 
        left_join(., tibble(index  = uni_id[i], raw_quantiles = tibble(these_quants) %>% list())) %>%
        left_join(., uncer.t) 
      
      tcomp.f.f
      
    }) %>% 
    bind_rows() %>%
    mutate(bootid = preds$bootid, .before = 1)
    
  return(all_cdf_info)
  
}

out_of_data_est_wrapper_adj <- function(preds, predict_data, fitting_scale, outpath, overwrite) {
  
  ## Set filenames
  save_filename <- paste(
    outpath
    , "/"
    , "predictions_"
    , preds$bootid
    , "_"
    , predict_data$chunk_id
    , ".csv"
    , sep = "")
  
  ## Check if saved file exists and not overwrite
  if (file.exists(save_filename) & !overwrite) {
    message("file already exists and can be loaded, skipping processing")
    return(save_filename)
  }
  
  model_fits <- preds$fitted_models[[1]]
  
  checktime_A <- system.time({
  
  ## First build the predictions
  prepared_predictions <- purrr::map(1:nrow(model_fits), .f = function(i) {
    tfit        <- list(model_fits[i, ])
    names(tfit) <- preds$bootid
    tp          <- predict_model(fitted_model_tib = tfit, predict_data = predict_data$chunk[[1]])
    tp
  }) %>% bind_rows() 
  
  })
  
  write.csv(checktime_A, paste("outputs/debug", "/", "checktime_A_", preds$bootid, "_", predict_data$chunk_id, ".csv", sep = ""))
  
  ## Next do the weighting of the quantiles based on species abundance
  prepared_predictions %<>% 
    group_by(index, Quantile) %>% 
    mutate(Prediction_S = weighted.mean(Prediction, Species_weight), .after = Prediction) %>%
    filter(Species == unique(Species)[1]) %>% 
    ungroup() %>%
    mutate(Species = "All", Species_weight = 1)
  
  ## Recording all quantiles
  all_quants    <- prepared_predictions %>% dplyr::select(Method, point_id, index, Quantile, Prediction) 
  
  quants_tibble <- tibble(all_quantiles = c(all_quants %>% pivot_wider(values_from = Prediction, names_from = Quantile) %>% list()))
  
  ## cdf_params for this boot
  cdfp <- preds$cdf_params[[1]]
  
  checktime_B <- system.time({
  
  ## Then calculate the cdfs for all of these points
  map_cdfs   <- build_cdf_pdf(
    preds             = tibble(chunk = prepared_predictions %>% list())
    , fitting_scale     = fitting_scale
    , smooth_zeros      = cdfp$smooth_zeros
    , smoothness_adjust = cdfp$smoothness_adjust
    , sero_at_zero      = cdfp$sero_at_zero
    , second_sero       = cdfp$second_sero
    , start_k           = cdfp$start_k
    , uni_point_id_name = "index"
    , debugging         = FALSE)
  
  })
  
  write.csv(checktime_B, paste("outputs/debug", "/", "checktime_B_", preds$bootid, "_", predict_data$chunk_id, ".csv", sep = ""))
  
  cdf_spots <- c(0.01, 0.05, 0.10, 0.25, 0.50, 0.60, 0.70, 0.80, 0.90, 0.95)
  cdf_names <- paste("cdf_", cdf_spots*100, sep = "")
  
  all_cdf_info <- purrr::map(1:nrow(map_cdfs), .f = function(i) {
    
    tcdf     <- map_cdfs[i, ]$cdfs[[1]] %>% mutate(Prediction = round(Prediction, 3))
    
    dist_from_lin_ord_mean <- (tcdf$cdf - tcdf$Prediction) %>% mean()
    dist_from_lin_ord_max  <- (tcdf$cdf - tcdf$Prediction) %>% max()
    
    cdf_moments            <- get_cdf_moments(tcdf$Prediction, tcdf$cdf)
    
    cdf_vals  <- tcdf %>% filter(Prediction %in% cdf_spots) %>% pull(cdf)
    
    ## Pull all of the summaries of the CDF together
    tcomp.f.f <- tibble(index = tcdf$index[1]) %>% 
      mutate(
        dist_from_lin_mean = dist_from_lin_ord_mean
        , dist_from_lin_max  = dist_from_lin_ord_max
        ## Seroprevalence values at different CDF values
        , !!!setNames(as.list(cdf_vals), cdf_names)
      ) %>% bind_cols(., cdf_moments)
    
    tcomp.f.f
    
  }) %>% 
    bind_rows() %>%
    mutate(bootid = preds$bootid, .before = 1)
  
  write.csv(all_cdf_info, save_filename)
  
  return(save_filename)
  
}

wasserstein_l2 <- function(f1, f2, dx) {
  sqrt(sum((f1 - f2)^2) * dx)
}

#' Join all-Africa data with the predictions
#'
#'
#' @title join_data_to_predictions_map

#' @param pred_map prepared_predictions_map target
#' @param pcas the estimated PCs; pcas target
#' @param cov_set full dataset for prediction; Africa_covariate_set target
#' @param join_col "point_id" if following current pipeline
#' @param species species for which to make full-Africa predictions
#' @return Tibble of cluster predictions joined with Africa covariates
#' @author Morgan Kain
#' @export

join_data_to_predictions_map <- function(pred_map, pcas, cov_set, join_col, species) {
  
  if (species == "All") {
    cov_set %<>% 
      dplyr::select(-Species_weight) %>%
      filter(Species == unique(Species)[1]) %>%
      mutate(Species = plyr::mapvalues(Species, from = unique(Species), to = "All"))
  } 
  
  dist_pred_summaries.j <- pred_map$dist_pred_summaries %>% bind_rows()
  pcastj                <- (pcas %>% filter(est_type == "separated") %>% pull(scores))[[1]] %>% dplyr::select(PC1, PC2, PC3, point_id)
  dist_pred_summaries   <- dist_pred_summaries.j %>% 
    rename(!!join_col := point_id) %>% 
    left_join(., cov_set, by = join_col) %>%
    left_join(., pcastj, by = join_col)
  
  dist_pred_summaries %<>% 
    group_by(Method) %>%
    mutate(sing_dist = sing_dist/max(sing_dist)) %>%
    ungroup() %>%
    relocate(contains("PC"), .before = "dist_from_lin_mean")
  
  all.map <- pred_map %>% 
    filter(est_type == "separated") %>%
    pull(all_cdf_dists) %>%
    do.call("rbind", .) %>%
    dplyr::select(-c(lwrn, uprn)) %>%
    mutate(
      mid = abs(mid)
    , mid = min(mid) / mid
    , clust = dat_clust[which(mid == 1)]
    ) %>% filter(dat_clust != clust) %>% 
    mutate(rel_dist_to_second = 1 - mid[which(mid == max(mid))]) %>% 
    dplyr::select(-dat_clust, -mid) %>%
    distinct() %>%
    ungroup() %>%
    left_join(., cov_set) %>%
    left_join(., (pcas %>% filter(est_type == "separated") %>% pull(scores))[[1]])
  
  return(
    list(
      pred_map            = dist_pred_summaries
    , pred_map_clust_dist = all.map
    )
  )
  
}

