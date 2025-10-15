#' Wrapper to classify the predicted cdf shapes for grid cells without y data
#'
#'
#' @title out_of_data_est_wrapper

#' @param preds fitted model
#' @param predict_data covaraites sets from outside of the main data for true out of sample prediction (without validation)
#' @param wmat_stuff Wasserstein distance matrix and summaries for the full dataset
#' @return Tibble of fine-grained predictions across full quantiles
#' @author Morgan Kain
#' @export

out_of_data_est_wrapper <- function(preds, predict_data, wmat_stuff) {
  
  ## First build the predictions
  for (i in 1:nrow(preds)) {
    
    tp <- build_predictions_wrapper(
      fitted_model = preds[i, ]
    , predict_data = predict_data$chunk[1][[1]]
    )
    
    if (i == 1) {
      prepared_predictions <- tp
    } else {
      prepared_predictions <- rbind(prepared_predictions, tp)
    }
    
  }
  
  prepared_predictions %<>% filter(index %in% unique(prepared_predictions$index)[1:10])
  
  ## Will retain the per-species and per-study type estimates as well, but also compute the
   ## average across these two covariates that are not available in the full-Africa data
  prepared_predictions.s <- prepared_predictions %>% 
    group_by(across(-c(Species, Outbreak_Numeric, point_id, Prediction))) %>%
    summarize(Prediction = mean(Prediction)) %>%
    ungroup() %>%
    mutate(point_id = index)
  
  ## Then calculate the cdfs for all of these points
  map_cdfs   <- build_cdf_pdf(preds = tibble(chunk = prepared_predictions %>% list())   , debugging = FALSE)
  map_cdfs.s <- build_cdf_pdf(preds = tibble(chunk = prepared_predictions.s %>% list()) , debugging = FALSE)
  
  cdf_list <- list(separated = map_cdfs, summarized = map_cdfs.s)
  
  ## Cluster both species/study type cdfs and summary cdfs
  both_pred <- purrr::pmap(list(cdf_list, names(cdf_list)), .f = function(these_cdfs, cdf_type) {
    
    uni_id     <- unique(these_cdfs$point_id)
    join_on    <- ifelse(cdf_type == "separated", "point_id", "index")
    p          <- 1
    
      for (i in seq_along(uni_id)) {
        
        tcdf       <- these_cdfs %>% filter(point_id == uni_id[i])
        uni_method <- unique(tcdf$Method)
        
        for (j in seq_along(uni_method)) {
          
          tcdf.t     <- tcdf %>% filter(Method == uni_method[j])
          cdf_matrix <- (wmat_stuff %>% filter(Method == uni_method[j]) %>% pull(cdfmat))[[1]]
          
          ## Then compare the distances between these cdfs and the established 
          ## clustered cdfs from the fitted data set
          cdfs_for_comparison <- rbind(
            (wmat_stuff %>% filter(Method == uni_method[j]) %>% pull(proto))[[1]]
            , (wmat_stuff %>% filter(Method == uni_method[j]) %>% pull(seps))[[1]]
          )
          
          for (k in 1:nrow(cdfs_for_comparison)) {
            
            tcomp.t <- cbind(
              cdfs_for_comparison[k, ]
              , data.frame(
                pred_dist = wasserstein_l2(
                  f1 = tcdf.t %>% pull(cdf)
                  , f2 = cdf_matrix[cdfs_for_comparison[k, ]$id, ]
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
          
          tcomp.f %<>% mutate(point_id = uni_id[i], Method = uni_method[j], .before = 1)
          
          if (p == 1) {
            tpred.f <- tcomp.f
          } else {
            tpred.f <- rbind(tpred.f, tcomp.f)
          }
        
          p <- p + 1
          
        }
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
        , .before = 1)
      
      return(dist_pred_summaries)
      
  })
  
  both_pred.out <- both_pred %>% do.call("rbind", .)
  
  return(both_pred.out)
  
}

wasserstein_l2 <- function(f1, f2, dx) {
  sqrt(sum((f1 - f2)^2) * dx)
}

#' Join all-Africa data with the predictions
#'
#'
#' @title join_data_to_predictions_map

#' @param pred_map prepared_predictions_map target
#' @param cov_set
#' @return Tibble of cluster predictions joined with Africa covariates
#' @author Morgan Kain
#' @export

join_data_to_predictions_map <- function(pred_map, cov_set) {
  
  pred_map %>% split_tibble(., "join_on") %>% 
    lapply(., FUN = function(x) {
      join_col <- unique(x$join_on)
      if (join_col == "index") {
        TAset <- cov_set %>% group_by(get(join_col)) %>% dplyr::slice(1) %>% ungroup()
      } else {
        TAset <- cov_set
      }
      x %<>% rename(!!join_col := point_id) %>% left_join(., TAset, by = join_col)
      if (join_col == "index") x %<>% mutate(Species = "Summary", Outbreak_Numeric = "Summary")
      x
    }) %>% do.call("rbind", .) %>%
    group_by(Method) %>%
    ## scale the distance of each predicted cdf to the empirical data cdfs to get
     ## a relative weighting of sorts for a type of "confidence" in the estimated cluster
     ## assignments for each of the new data points
    mutate(sing_dist = sing_dist/max(sing_dist))
  
}

