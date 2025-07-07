#' Identify clusters of cdf to highlight those top candidates for hyper-endemicity
#' and epidemic regimes
#'
#'
#' @title calculate_distributional_summaries

#' @param all_dat Complete data
#' @param holdout_dat The holdout data
#' @param preds Predicted cdfs
#' @param methods Which methods to calc for
#' @param known_cats TRUE if using simulated data b/c we know truth
#' @param num_out Number of each estimated category to highlight as exclusive members
#' @return Tibble of predicted classes as well as confusion matrix if using simulated data
#' @author Morgan Kain
#' @export

calculate_distributional_summaries <- function(
    all_dat, holdout_dat, preds, methods, known_cats, num_out
    ) {
  
  for (k in seq_along(methods)) {
  
  cdat <- all_dat %>% 
    left_join(., holdout_dat) %>%
    filter(!is.na(holdout_id)) %>%
    dplyr::select(holdout_id, epi, has_rift)
  
  cdf_matrix <- preds %>% 
    filter(Method == methods[k]) %>% 
    dplyr::select(holdout_id, Prediction, cdf) %>%
    pivot_wider(values_from = cdf, names_from = Prediction) %>%
    dplyr::select(-holdout_id) %>% as.matrix()
  
  ## Assuming equidistant grid for all cdfs and all same values for cdfs
  n_samples <- nrow(cdf_matrix)
  dx        <- preds$Prediction[2] - preds$Prediction[1]
  
  if (known_cats) {
    true_labels <- cdat %>% 
      mutate(class = ifelse(has_rift == 0, "None", ifelse(epi == 1, "Epi", "End"))) 
  } else {
    true_labels <- cdat %>% mutate(class = "Truth Unknown") 
  }

  ## Pairwise 1D Wasserstein distance between CDFs
  wasserstein_matrix <- matrix(0, n_samples, n_samples)
  
  for (i in 1:n_samples) {
    for (j in i:n_samples) {
      d2 <- sum((cdf_matrix[i, ] - cdf_matrix[j, ])^2) * dx
      wasserstein_matrix[i, j] <- sqrt(d2)
      wasserstein_matrix[j, i] <- sqrt(d2)
    }
  }
  
  ## Hierarchical clustering
  hc       <- hclust(as.dist(wasserstein_matrix), method = "ward.D2")
  clusters <- cutree(hc, k = 3)
  
  ## Get most separating CDFs
  sep_df <- get_extreme_separators(wasserstein_matrix, clusters, 5)
  
  preds.pred <- preds %>% 
    filter(Method == methods[k]) %>%
    dplyr::select(-pdf) %>%
    left_join(., true_labels %>% dplyr::select(holdout_id, class)) %>%
    left_join(., data.frame(predicted_cluster = clusters) %>% 
                mutate(holdout_id = seq(n()), .before = 1)
    ) %>% 
    mutate(predicted_cluster = as.factor(predicted_cluster)) %>%
    mutate(extreme_example = ifelse(holdout_id %in% sep_df$id, 1, 0) %>% as.factor())
  
  estimated_cluster <- preds.pred %>% 
    group_by(Method, holdout_id) %>% 
    dplyr::slice(1) %>%
    left_join(., holdout_dat)
  
  ## Create confusion matrix
  conf_mat <- table(Predicted = clusters, True = true_labels$class)
  conf_df  <- as.data.frame(conf_mat)
  
  ## cdf clusters gg 
  gg.1 <- ggplot(preds.pred, aes(Prediction, cdf, group = holdout_id
                         , color = predicted_cluster
                         , linewidth = extreme_example)) +
    scale_linewidth_discrete(range = c(0.25, 3), name = "Confident Example") +
    scale_color_brewer(palette = "Dark2", name = "Predicted Cluster") +
    geom_line(alpha = 0.2) +
    labs(title = "Clustered CDFs (by Wasserstein Distance)", y = "CDF", x = "x") 
  
  ## confusion matrix gg
  gg.2 <- ggplot(conf_df, aes(x = True, y = Predicted, fill = Freq)) +
    geom_tile(color = "white") +
    geom_text(aes(label = Freq), color = "black", size = 5) +
    scale_fill_gradient(low = "white", high = "steelblue") +
    labs(
      title = "Confusion Matrix: Cluster vs True Class",
      x = "True Class",
      y = "Cluster"
    ) 
  
  gg.3 <- estimated_cluster %>% 
    ungroup() %>%
    dplyr::select(Method, predicted_cluster, contains("x"), -extreme_example) %>%
    pivot_longer(-c(Method, predicted_cluster)) %>% {
    ggplot(., aes(predicted_cluster, value)) + 
      geom_violin(aes(colour = name, fill = name), alpha = 0.3) +
        scale_color_brewer(palette = "Dark2", name = "Covariate") +
        scale_fill_brewer(palette = "Dark2", name = "Covariate") +
        xlab("Predicted Cluster") +
        ylab("Covariate Value")
  }
  
  if (k == 1) {
    out.frame <- tibble(
      Method         = methods[k]
    , clusters       = estimated_cluster %>% list()
    , confusion      = conf_mat %>% list()
    , cluster_plot   = gg.1 %>% list()
    , confusion_plot = gg.2 %>% list()
    , cov_clust_plot = gg.3 %>% list()
    )
  } else {
    out.frame <- rbind(
      out.frame
    , tibble(
        Method         = methods[k]
      , clusters       = estimated_cluster %>% list()
      , confusion      = conf_mat %>% list()
      , cluster_plot   = gg.1 %>% list()
      , confusion_plot = gg.2 %>% list()
      , cov_clust_plot = gg.3 %>% list()
    )
    )
  }

  }

  return(out.frame)
    
}

get_extreme_separators <- function(distance_matrix, cluster_labels, num_out) {
  n <- length(cluster_labels)
  unique_clusters <- sort(unique(cluster_labels))
  result <- data.frame()
  
  for (cl in unique_clusters) {
    in_cluster <- which(cluster_labels == cl)
    out_cluster <- which(cluster_labels != cl)
    
    # For each member in this cluster, compute average distance to ALL members in other clusters
    inter_dists <- sapply(in_cluster, function(i) {
      mean(distance_matrix[i, out_cluster])
    })
    
    # Find the index with the maximum mean inter-cluster distance
    max_idx <- in_cluster[which(inter_dists %in% (sort(inter_dists) %>% rev())[1:num_out])]
    
    result <- rbind(
      result
    , data.frame(
       id      = max_idx
     , cluster = cl
     , type    = "max_sep"
    ))
  }
  return(result)
}

