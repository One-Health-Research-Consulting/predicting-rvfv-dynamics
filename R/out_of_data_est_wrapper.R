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
  
  ## Then calculate the cdfs for all of these points
  map_cdfs <- build_cdf_pdf(preds = tibble(chunk = prepared_predictions %>% list()))
  
  uni_id <- unique(map_cdfs$point_id)
  
  p <- 1
  for (i in seq_along(uni_id)) {
    
    tcdf       <- map_cdfs %>% filter(point_id == uni_id[i])
    uni_method <- unique(tcdf$Method)
    
    for (j in seq_along(uni_method)) {
     
      tcdf.t <- tcdf %>% filter(Method == uni_method[j])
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
  
  dist_pred_summaries %<>% filter(pred_dist == min(pred_dist)) %>% 
    arrange(desc(sing_dist)) %>%
    dplyr::select(-id)
  
  return(dist_pred_summaries)

}

## Similar to the above but adjusting innards to refit a new clustering with the single
 ## additional out of sample data point for evaluating group ID and distance to the other
 ## groups
out_of_data_est_wrapper_alt <- function(preds, predict_data, wmat_stuff) {
  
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
  
  ## Then calculate the cdfs for all of these points
  map_cdfs <- build_cdf_pdf(preds = tibble(chunk = prepared_predictions %>% list()))
  
  uni_id <- unique(map_cdfs$point_id)
  
  p <- 1
  for (i in seq_along(uni_id)) {
    
    tcdf       <- map_cdfs %>% filter(point_id == uni_id[i])
    uni_method <- unique(tcdf$Method)
    
    for (j in seq_along(uni_method)) {
      
      tcdf.t     <- tcdf %>% filter(Method == uni_method[j])
      cdf_matrix <- (wmat_stuff %>% filter(Method == uni_method[j]) %>% pull(cdfmat))[[1]]
      
      cdf_matrix <- rbind(cdf_matrix, tcdf.t$cdf)
      n_samples  <- nrow(cdf_matrix)
      
      ## Pairwise 1D Wasserstein distance between CDFs
      this_wmat <- (wmat_stuff %>% filter(Method == uni_method[j]) %>% pull(wmat))[[1]]
      new_wmat  <- matrix(0, nrow = nrow(this_wmat) + 1, ncol = ncol(this_wmat) + 1)
      new_wmat[1:nrow(this_wmat), 1:ncol(this_wmat)] <- this_wmat
      
      for (k in 1:n_samples) {
        d2 <- sum((cdf_matrix[n_samples, ] - cdf_matrix[k, ])^2) * 0.001
        new_wmat[n_samples, k] <- sqrt(d2)
        new_wmat[k, n_samples] <- sqrt(d2)
      }
      
      ## Hierarchical clustering
      hc       <- hclust(as.dist(new_wmat), method = "ward.D2")
      clusters <- cutree(hc, k = 3)
      
      ## Cluster and distance to the other clusters
      tcomp.f <- get_dist_mean(new_wmat, clusters, n_samples) %>% 
        mutate(point_id = uni_id[i], Method = uni_method[j], .before = 1)
      
      if (p == 1) {
        tpred.f <- tcomp.f
      } else {
        tpred.f <- rbind(tpred.f, tcomp.f)
      }
      
      p <- p + 1
      
    }
  }
  
  return(tpred.f)
  
}

wasserstein_l2 <- function(f1, f2, dx) {
  sqrt(sum((f1 - f2)^2) * dx)
}


