#' Identify clusters of cdf to highlight those top candidates for hyper-endemicity
#' and epidemic regimes
#'
#'
#' @title calculate_distributional_summaries

#' @param dat Complete data
#' @param preds Predicted cdfs
#' @param known_cats TRUE if using simulated data b/c we know truth
#' @param num_out Number of each estimated category to highlight as exclusive members
#' @param clust_number Either a number or "optimal" for dynamic clustering
#' @return Tibble of predicted classes as well as confusion matrix if using simulated data
#' @author Morgan Kain
#' @export

calculate_distributional_summaries <- function(dat, preds, known_cats, num_out, clust_number) {
  
  bootid <- names(preds) %>% as.numeric()
  preds  <- preds[[1]]
  
  preds.cdf   <- preds %>% dplyr::select(cdfs) %>% unnest(cols = "cdfs")
  preds.uncer <- preds %>% dplyr::select(uncert) %>% unnest(cols = "uncert")
  
  raw_ids <- apply(
      preds.cdf$raw_id_new %>% matrix()
    , 1
    , FUN = function(x) strsplit(x, "-")[[1]][1]
  ) %>% as.numeric()
  
  ## Some double checking just in case
  preds.cdf %<>% mutate(raw_id_check = raw_ids, .after = raw_id_new) %>%
    filter(raw_id_check %in% dat$raw_id) %>%
    arrange(raw_id_check, raw_id_new, Prediction)

  dat %<>% filter(raw_id %in% unique(preds.cdf$raw_id_check)) %>% arrange(raw_id)
  
  if (any(dat$raw_id != unique(preds.cdf$raw_id_check))) {
    stop("some ids not aligning some debugging needed")
  }
  
  cdfgrid <- preds.cdf %>% filter(raw_id_check == unique(raw_id_check)[1]) %>% pull(Prediction)
  
  cdf_matrix <- preds.cdf %>% 
    dplyr::select(raw_id_new, Prediction, cdf) %>%
    pivot_wider(values_from = cdf, names_from = Prediction)
  
  these_point_ids <- cdf_matrix$raw_id_new
  raw_ids         <- unique(preds.cdf$raw_id_check)
  
  cdf_matrix           %<>% dplyr::select(-raw_id_new) %>% as.matrix()
  rownames(cdf_matrix) <- raw_ids
  
  ## Assuming equidistant grid for all cdfs and all same values for cdfs
  n_samples <- nrow(cdf_matrix)
  dx        <- 0.001
  
  if (known_cats) {
    true_labels <- dat %>% mutate(class = ifelse(has_rift == 0, "None", ifelse(epi == 1, "Epi", "End"))) 
  } else {
    true_labels <- dat %>% mutate(class = "Truth Unknown") 
  }

  ## Pairwise 1D Wasserstein distance between CDFs
  wasserstein_matrix           <- matrix(0, n_samples, n_samples)
  rownames(wasserstein_matrix) <- raw_ids
  colnames(wasserstein_matrix) <- raw_ids
  
  for (i in 1:n_samples) {
    for (j in i:n_samples) {
      d2 <- sum((cdf_matrix[i, ] - cdf_matrix[j, ])^2) * dx
      wasserstein_matrix[i, j] <- sqrt(d2)
      wasserstein_matrix[j, i] <- sqrt(d2)
    }
  }
  
  ## Sorting of estimated cdfs 
   ## First option is Hierarchical clustering by building a dendogram and then
   ## splitting the tree into a specific number of groups or a dynamic number of groups
  hc           <- hclust(as.dist(wasserstein_matrix), method = "ward.D2")
  if (class(clust_number) == "numeric") {
    clusters   <- cutree(hc, k = 5)
  } else if (class(clust_number) == "character") {
    if (clust_number == "optimal") {
      clusters   <- cutreeDynamic(hc, distM = wasserstein_matrix)
    } else {
      stop("Provide either `optimal` or a number for parameter clust_number")
    }
  } else {
    stop("Provide either `optimal` or a number for parameter clust_number")
  }
  
  clusters <- setNames(clusters, rownames(wasserstein_matrix))
  
  #plot(hc, labels = FALSE, main = "Hierarchical Clustering (Wasserstein)")
  #rect.hclust(hc, k = 5, border = 1:5)
#  preds.cdf %>% 
#    left_join(
#      .
#      , data.frame(raw_id_check = unique(preds.cdf$raw_id_check) %>% as.character()) %>% 
#                left_join(tibble(raw_id_check = names(clusters), clust = unname(clusters))) %>%
#        mutate(raw_id_check = as.numeric(raw_id_check))) %>% 
#    mutate(clust = as.character(clust)) %>% {
#      ggplot(., aes(Prediction, cdf)) + 
#        geom_line(aes(group = interaction(raw_id_check, clust), colour = clust), alpha = 0.2) +
#        scale_colour_brewer(palette = "Dark2") 
#    }
  
  ## Second option is to determine how far from linear each cdf is and then sort them
   ## The theory here being that the closer to linear the more endemic, then a transition
   ## through epidemic to unsuitable 
  
  dist_from_lin_ord_mean <- apply(cdf_matrix, 1, FUN = function(x) { (x - cdfgrid) %>% mean() }) 
  dist_from_lin_ord_max  <- apply(cdf_matrix, 1, FUN = function(x) { (x - cdfgrid) %>% max() })
  cdf_moments            <- apply(cdf_matrix, 1, FUN = function(x) { get_cdf_moments(cdfgrid, x) }) %>% do.call("rbind", .)
  dist_from_lin_ord      <- tibble(
    raw_id             = raw_ids
  , dist_from_lin_mean = dist_from_lin_ord_mean
  , dist_from_lin_max  = dist_from_lin_ord_max
  ) %>% bind_cols(., cdf_moments)

  ## Get most separating CDFs
  sep_df   <- get_extreme_separators(wasserstein_matrix, clusters, 1)
  
  ## And the most proto-typical CDFs within group
  proto_df <- get_prototypes(wasserstein_matrix, clusters)
  
  ## Be extra careful with joining
  pred_clusts <- data.frame(raw_id = unique(preds.cdf$raw_id_check) %>% as.character()) %>% 
                    left_join(tibble(raw_id = names(clusters), clust = unname(clusters)))
  
  clusters.sep <- pred_clusts %>%
    left_join(., sep_df) %>% 
    mutate(extreme_example = ifelse(is.na(cluster), 0, 1)) %>%
    dplyr::select(-cluster, -type) %>% 
    left_join(., proto_df) %>% 
    mutate(proto_example = ifelse(is.na(cluster), 0, 1)) %>%
    dplyr::select(-cluster, -type) %>% 
    left_join(., true_labels %>% dplyr::select(raw_id, class) %>% mutate(raw_id = as.character(raw_id))) %>%
    rename(raw_id_check = raw_id, predicted_cluster = clust) %>%
    mutate(raw_id_check = as.numeric(raw_id_check))
  
  preds.pred <- preds.cdf %>% 
    dplyr::select(-pdf) %>%
    left_join(., clusters.sep) %>% 
    mutate(
      predicted_cluster = as.factor(predicted_cluster)
    , extreme_example   = as.factor(extreme_example)
    )
  
  estimated_cluster <- preds.pred %>% 
    group_by(raw_id_check) %>% 
    dplyr::slice(1) %>%
    left_join(., preds.uncer) %>%
    rename(raw_id = raw_id_check) %>%
    left_join(., dat)
  
  ## Create confusion matrix
  conf_mat <- table(Predicted = clusters, True = true_labels$class)
  conf_df  <- as.data.frame(conf_mat)
  
  ## cdf clusters gg 
  gg.1 <- ggplot(preds.pred, aes(Prediction, cdf, group = as.factor(raw_id_check)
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
  
  if (any(grepl("x1", names(estimated_cluster)))) {
  
  gg.3 <- estimated_cluster %>% 
    ungroup() %>%
    dplyr::select(Method, predicted_cluster, contains("x"), -extreme_example, -x_coord) %>%
    pivot_longer(-c(Method, predicted_cluster)) %>% {
    ggplot(., aes(predicted_cluster, value)) + 
      geom_violin(aes(colour = name, fill = name), alpha = 0.3) +
        scale_color_brewer(palette = "Dark2", name = "Covariate") +
        scale_fill_brewer(palette = "Dark2", name = "Covariate") +
        xlab("Predicted Cluster") +
        ylab("Covariate Value")
    }
  
  } else {
    
    gg.3 <- NA
    
  }
  
    out.frame <- tibble(
        bootid         = bootid
      , dist_from_lin  = dist_from_lin_ord %>% list()
      , clusters       = estimated_cluster %>% list()
      , confusion      = conf_mat %>% list()
      , cluster_plot   = gg.1 %>% list()
      , confusion_plot = gg.2 %>% list()
      , cov_clust_plot = gg.3 %>% list()
      , cdfmat         = cdf_matrix %>% list()
      , wmat           = wasserstein_matrix %>% list()
      , clusts         = hc %>% list()
      , proto          = proto_df %>% list()
      , seps           = sep_df %>% list()
    )

  return(out.frame)
    
}

get_dist_mean          <- function(distance_matrix, cluster_labels, out_of_sample) {
  
  n               <- length(cluster_labels)
  unique_clusters <- sort(unique(cluster_labels))
  result          <- data.frame()
  
  for (cl in unique_clusters) {
    in_cluster  <- which(cluster_labels == cl)
    
    ## Average distance from new data point to the members of the other clusters
    dists <- mean(distance_matrix[in_cluster, out_of_sample])
    
    result <- data.frame(cluster = cl, dists = dists)
    
    if (cl == 1) {
      result.f <- result
    } else {
      result.f <- rbind(result.f, result)
    }
  }
  
  result.f %>% 
    mutate(truth = cluster_labels[out_of_sample]) %>% 
    filter(cluster != truth) %>%
    group_by(truth) %>%
    summarize(strength = mean(dists))
}
get_extreme_separators <- function(distance_matrix, cluster_labels, num_out) {
 
  n               <- length(cluster_labels)
  unique_clusters <- sort(unique(cluster_labels))
  result          <- data.frame()
  
  for (cl in unique_clusters) {
    in_cluster  <- which(cluster_labels == cl)
    out_cluster <- which(cluster_labels != cl)
    
    # For each member in this cluster, compute average distance to ALL members in other clusters
    inter_dists <- sapply(in_cluster, function(i) { mean(distance_matrix[i, out_cluster]) })
    
    # Find the index with the maximum mean inter-cluster distance
    max_idx <- names(in_cluster)[which(inter_dists %in% (sort(inter_dists) %>% rev())[1:num_out])]
    
    result <- rbind(
      result
    , data.frame(
       raw_id  = max_idx
     , cluster = cl
     , type    = "max_sep"
    ))
  }
  return(result)
}
get_prototypes         <- function(distance_matrix, cluster_labels) {
  cluster_ids    <- sort(unique(cluster_labels))
  prototype_info <- data.frame()
  
  for (cl in cluster_ids) {
    members  <- which(cluster_labels == cl)
    sub_dist <- distance_matrix[members, members]
    if (class(sub_dist)[1] == "numeric") { sub_dist <- matrix(sub_dist) }
    
    # Compute mean distance to all others in same cluster
    mean_dists    <- rowMeans(sub_dist)
    prototype_idx <- names(members)[which.min(mean_dists)]
    
    prototype_info <- rbind(prototype_info, data.frame(
      raw_id  = prototype_idx
    , cluster = cl
    , type    = "prototype"
      ))
  }
  prototype_info
}
get_cdf_moments        <- function(q, Fq) {
  
  stopifnot(length(q) == length(Fq))
  o  <- order(q)
  q  <- q[o]
  Fq <- Fq[o]
  
  ## optional: enforce valid CDF (monotone, clipped)
  Fq <- pmin(1, pmax(0, Fq))
  Fq <- cummax(Fq)
  
  S  <- 1 - Fq 
  dq <- diff(q)
  
  ## trapezoid integrals
  trapz <- function(y, xdiff) sum((y[-1] + y[-length(y)]) * xdiff / 2)
  
  EX   <- trapz(S, dq)                 ## E[Q] = ∫ S(q) dq
  EX2  <- trapz(2 * q * S, dq)         ## E[Q^2] = ∫ 2q S(q) dq
  varX <- EX2 - EX^2
  
  data.frame(cdf_mean = EX, cdf_var = varX, cdf_second_moment = EX2)
}
explore_estimated_distributions <- function(dist_sum, africa_regions) {
  
  points_sf <- st_as_sf(dist_sum, coords = c("lon", "lat"), crs = 4326)
  points_sf <- st_transform(points_sf, st_crs(africa_regions))
  points_with_region <- st_join(points_sf, africa_regions[, c("country", "region")], join = st_within) %>%
    mutate(
      longitude = st_coordinates(.)[, 1]
    , latitude  = st_coordinates(.)[, 2]
    )
  points_with_region <- points_with_region %>% st_drop_geometry() %>%
    mutate(country = countrycode(country, origin = "iso3c", destination = "country.name"))

  dist_by_country <- points_with_region %>% 
    dplyr::select(Method, country, region, predicted_cluster, extreme_example, proto_example) %>%
    group_by(Method, country) %>%
    summarize(
      p1 = length(which(predicted_cluster == "1")) / n()
    , p2 = length(which(predicted_cluster == "2")) / n()
    , p3 = length(which(predicted_cluster == "3")) / n()
    ) %>% 
    ungroup() %>% 
    pivot_longer(-c(Method, country)) %>%
    filter(!is.na(country))
  
  dist_by_country.rf  <- dist_by_country %>% filter(Method == "rf")
  dist_by_country.gbm <- dist_by_country %>% filter(Method == "gbm")
  
  dist_by_country.rf %>% {
      ggplot(., aes(value, country, fill = name)) +
        geom_bar(stat = "identity", position = "stack") +
      theme(axis.text.y = element_text(size = 10)) +
      xlab("Proportion") + ylab("Country") +
      scale_fill_brewer(palette = "Dark2", name = "Prediction")
    }
    
  
}



