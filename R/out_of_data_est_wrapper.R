#' Wrapper to classify the predicted cdf shapes for grid cells without y data
#'
#'
#' @title out_of_data_est_wrapper

#' @param preds fitted model
#' @param predict_data covaraites sets from outside of the main data for true out of sample prediction (without validation)
#' @param cdfmat The full predicted cdfs for all of the empirical data 
#' @param proto the prototypical cdf shapes
#' @param seps the most unique of the cdf shapes
#' @param best_cdf_param_set best_cdf_param_set
#' @param fitting_scale fitting_scale
#' @param Method which modeling method
#' @return Tibble of fine-grained predictions across full quantiles
#' @author Morgan Kain
#' @export

out_of_data_est_wrapper <- function(preds, pred_clusts, predict_data, cdfmat, proto, seps, best_cdf_param_set, fitting_scale, Method) {
  
  ## First build the predictions
  for (i in 1:nrow(preds)) {
    
    tp <- predict_model(
      fitted_model_tib = preds[i, ]
    , predict_data     = predict_data$chunk[[1]]
    )

    if (i == 1) {
      prepared_predictions <- tp
    } else {
      prepared_predictions <- rbind(prepared_predictions, tp)
    }
    
  }
  
  ## Recording all quantiles
  all_quants   <- prepared_predictions %>% dplyr::select(Method, point_id, index, Quantile, Prediction) 
  all_quants.s <- all_quants %>% group_by(Method, index, Quantile) %>% 
    summarize(Prediction = mean(Prediction)) %>% ungroup()
  
  quants_tibble <- tibble(
    all_quantiles = c(
      all_quants   %>% pivot_wider(values_from = Prediction, names_from = Quantile) %>% list()
    , all_quants.s %>% pivot_wider(values_from = Prediction, names_from = Quantile) %>% list()
    ))
  
  ## Will retain the per-species and per-study type estimates as well, but also compute the
   ## average across these two covariates that are not available in the full-Africa data
  prepared_predictions.s <- prepared_predictions %>% 
    group_by(across(-c(Species, Outbreak_Numeric, point_id, Prediction))) %>%
    summarize(Prediction = mean(Prediction)) %>%
    ungroup() %>%
    mutate(point_id = index)
  
  ## Then calculate the cdfs for all of these points
  map_cdfs   <- build_cdf_pdf(
    preds             = tibble(chunk = prepared_predictions %>% list())
  , fitting_scale     = fitting_scale
  , smooth_zeros      = best_cdf_param_set$smooth_zeros
  , smoothness_adjust = best_cdf_param_set$smoothness_adjust
  , sero_at_zero      = best_cdf_param_set$sero_at_zero
  , second_sero       = best_cdf_param_set$second_sero
  , start_k           = best_cdf_param_set$start_k
  , debugging         = FALSE)
  map_cdfs.s <- build_cdf_pdf(
    preds             = tibble(chunk = prepared_predictions.s %>% list())
  , fitting_scale     = fitting_scale
  , smooth_zeros      = best_cdf_param_set$smooth_zeros
  , smoothness_adjust = best_cdf_param_set$smoothness_adjust
  , sero_at_zero      = best_cdf_param_set$sero_at_zero
  , second_sero       = best_cdf_param_set$second_sero
  , start_k           = best_cdf_param_set$start_k
  , debugging         = FALSE)
  
  map_cdfs   <- tibble(
    cdfs        = (map_cdfs$cdfs %>% bind_rows()) %>% list()
  , uncertainty = (map_cdfs$uncert %>% bind_rows()) %>% list())
  map_cdfs.s <- tibble(
    cdfs        = (map_cdfs.s$cdfs %>% bind_rows()) %>% list()
  , uncertainty = (map_cdfs.s$uncert %>% bind_rows()) %>% list())
  
  cdf_list <- bind_rows(map_cdfs, map_cdfs.s) %>% mutate(cdf_type = c("separated", "summarized"))
  
  ## Cluster both species/study type cdfs and summary cdfs
  both_pred <- purrr::pmap(cdf_list, .f = function(cdfs, uncertainty, cdf_type) {
    
    uni_id     <- unique(cdfs$point_id)
    join_on    <- ifelse(cdf_type == "separated", "point_id", "index")
    p          <- 1
    
    for (i in seq_along(uni_id)) {
        
        tcdf       <- cdfs %>% filter(point_id == uni_id[i])
        
        ## Compare this cdf to all of the cdfs of the data
        all_cumu_dist <- apply(cdfmat, 1, FUN = function(x) sum(x - tcdf$cdf))
        all_cumu_dist <- tibble(
          point_id  = uni_id[i]
        , id        = pred_clusts$point_id
        , dat_clust = pred_clusts$predicted_cluster
        , dist      = all_cumu_dist 
        ) %>% group_by(point_id, dat_clust) %>%
          summarize(
            lwrn = quantile(dist, 0.200)
          , mid  = quantile(dist, 0.500)
          , uprn = quantile(dist, 0.800)
          )

        ## Then compare the distances between these cdfs and the established 
         ## clustered cdfs from the fitted data set
        cdfs_for_comparison <- rbind(proto, seps)
          
          for (k in 1:nrow(cdfs_for_comparison)) {
            
            tcomp.t <- cbind(
              cdfs_for_comparison[k, ]
              , data.frame(
                pred_dist = wasserstein_l2(
                  f1 = tcdf %>% pull(cdf)
                , f2 = cdfmat[cdfs_for_comparison[k, ]$id, ]
                , dx = 0.001
                )
              )
            )
            
            if (k == 1) {
              tcomp.f <- tcomp.t
            } else {
              tcomp.f <- rbind(tcomp.f, tcomp.t)
            }
            
          }
          
          tcomp.f %<>% mutate(point_id = uni_id[i], Method = Method, .before = 1)
          
          tcdf %<>% mutate(Prediction = round(Prediction, 3))
          dist_from_lin_ord_mean <- (tcdf$cdf - tcdf$Prediction) %>% mean()
          dist_from_lin_ord_max  <- (tcdf$cdf - tcdf$Prediction) %>% max()
          
          ## Seroprevalence values at different CDF values
          sero_1                  <- tcdf %>% filter(cdf >= 0.01) %>% dplyr::slice(1) %>% pull(Prediction)
          sero_5                  <- tcdf %>% filter(cdf >= 0.05) %>% dplyr::slice(1) %>% pull(Prediction)
          sero_10                 <- tcdf %>% filter(cdf >= 0.10) %>% dplyr::slice(1) %>% pull(Prediction)
          sero_25                 <- tcdf %>% filter(cdf >= 0.25) %>% dplyr::slice(1) %>% pull(Prediction)
          sero_50                 <- tcdf %>% filter(cdf >= 0.50) %>% dplyr::slice(1) %>% pull(Prediction)
          sero_80                 <- tcdf %>% filter(cdf >= 0.80) %>% dplyr::slice(1) %>% pull(Prediction)
          sero_90                 <- tcdf %>% filter(cdf >= 0.90) %>% dplyr::slice(1) %>% pull(Prediction)
          sero_95                 <- tcdf %>% filter(cdf >= 0.95) %>% dplyr::slice(1) %>% pull(Prediction)
          
          ## CDF Density at various seroprevalence values
          cdf_1                  <- tcdf %>% filter(Prediction == 0.01) %>% pull(cdf)
          cdf_5                  <- tcdf %>% filter(Prediction == 0.05) %>% pull(cdf)
          cdf_10                 <- tcdf %>% filter(Prediction == 0.10) %>% pull(cdf)
          cdf_25                 <- tcdf %>% filter(Prediction == 0.25) %>% pull(cdf)
          cdf_50                 <- tcdf %>% filter(Prediction == 0.50) %>% pull(cdf)
          cdf_80                 <- tcdf %>% filter(Prediction == 0.80) %>% pull(cdf)
          cdf_90                 <- tcdf %>% filter(Prediction == 0.90) %>% pull(cdf)
          cdf_95                 <- tcdf %>% filter(Prediction == 0.95) %>% pull(cdf)
          
          cdf_moments            <- get_cdf_moments(tcdf$Prediction, tcdf$cdf)
          
          tcomp.f  %<>% mutate(
            dist_from_lin_mean = dist_from_lin_ord_mean
          , dist_from_lin_max  = dist_from_lin_ord_max
          , sero_1             = sero_1
          , sero_5             = sero_5
          , sero_10            = sero_10
          , sero_25            = sero_25
          , sero_50            = sero_50
          , sero_80            = sero_80
          , sero_90            = sero_90
          , sero_95            = sero_95
          , cdf_1              = cdf_1
          , cdf_5              = cdf_5
          , cdf_10             = cdf_10
          , cdf_25             = cdf_25
          , cdf_50             = cdf_50
          , cdf_80             = cdf_80
          , cdf_90             = cdf_90
          , cdf_95             = cdf_95
            ) %>% bind_cols(., cdf_moments)
          
          if (p == 1) {
            tpred.f         <- tcomp.f
            all_cumu_dist.f <- all_cumu_dist
          } else {
            tpred.f         <- rbind(tpred.f, tcomp.f)
            all_cumu_dist.f <- rbind(all_cumu_dist.f, all_cumu_dist)
          }
        
          p <- p + 1
          
        }
    
      ## Determine max adherence to one group vs the other groups
      dist_pred_summaries <- tpred.f %>% 
        group_by(point_id, Method, type) %>%
        mutate(
          min_dist  = min(pred_dist)
        , sing_dist = mean(pred_dist[pred_dist != min(min_dist)]) - min_dist
        )
      
      dist_pred_summaries %<>% 
        filter(pred_dist == min(pred_dist)) %>% 
        arrange(desc(sing_dist)) %>%
        dplyr::select(-id)
      
      dist_pred_summaries %<>% 
        mutate(
          est_type = cdf_type
        , join_on  = join_on
        , .before = 1) %>% 
        left_join(., uncertainty)
      
      return(
        tibble(
          dist_pred_summaries = dist_pred_summaries %>% list()
        , all_cdf_dists       = all_cumu_dist.f %>% list()
          )
      )
      
  })
  
  both_pred.out <- both_pred %>% do.call("rbind", .) %>% distinct()
  
  return(
    both_pred.out %>% 
      mutate(est_type = c("separated", "summarized"), .before = 1) %>%
      bind_cols(., quants_tibble)
  )
  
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
#' @return Tibble of cluster predictions joined with Africa covariates
#' @author Morgan Kain
#' @export

join_data_to_predictions_map <- function(pred_map, pcas, cov_set) {
  
  summ.map <- pred_map$dist_pred_summaries %>% 
    do.call("rbind", .) %>%
    split_tibble(., "join_on") %>% 
    lapply(., FUN = function(x) {
      join_col <- unique(x$join_on)
      if (join_col == "index") {
        TAset  <- cov_set %>% group_by(get(join_col)) %>% dplyr::slice(1) %>% ungroup()
        pcastj <- (pcas %>% filter(est_type == "summarized") %>% pull(scores))[[1]] %>%
          dplyr::select(PC1, PC2, PC3, index)
      } else {
        TAset  <- cov_set
        pcastj <- (pcas %>% filter(est_type == "separated") %>% pull(scores))[[1]] %>%
          dplyr::select(PC1, PC2, PC3, point_id)
      }
      x %<>% rename(!!join_col := point_id) %>% 
        left_join(., TAset, by = join_col) %>%
        left_join(., pcastj, by = join_col)
      if (join_col == "index") x %<>% mutate(Species = "Summary", Outbreak_Numeric = "Summary")
      x
    }) %>% do.call("rbind", .) %>%
    group_by(Method) %>%
    ## scale the distance of each predicted cdf to the empirical data cdfs to get
    ## a relative weighting of sorts for a type of "confidence" in the estimated cluster
    ## assignments for each of the new data points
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
    left_join(., (pcas %>% filter(est_type == "summarized") %>% pull(scores))[[1]])
  
  return(
    list(
      pred_map            = summ.map
    , pred_map_clust_dist = all.map
    )
  )
  
}

