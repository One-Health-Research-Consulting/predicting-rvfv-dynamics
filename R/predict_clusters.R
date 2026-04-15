#' Determine clusters from all of the predictions
#'
#'
#' @title predict_clusters

#' @param preds prepared_predictions_map
#' @param dat Africa_covariate_set
#' @param lwr what seroprevalence value defines "low"
#' @param mid what seroprevalence value defines the lower bound of "middle"
#' @param upr what seroprevalence value defines the lower bound of "upper"
#' @param mid_cutoff_upr value of middle zone seroprevalence values above which to assign a category
#' @param mid_cutoff_lwr value of middle zone seroprevalence values below which to assign another category
#' @param upr_cutoff for all mid values below mid_cutoff_lwr, how to further split values
#' @param high_cert_cutoff proportion of bootstraps in the same cluster above which the prediction is considered high certainty
#' @param low_cert_cutoff proportion of bootstraps in the same cluster below which the prediction is considered high UNcertainty
#' @return tibble of predictions and a map
#' @author Morgan Kain
#' @export

predict_clusters <- function(preds, dat, lwr, mid, upr,
                             mid_cutoff_upr, mid_cutoff_lwr, upr_cutoff,
                             high_cert_cutoff, low_cert_cutoff) {
  
  ## nboot 
  nboot <- n_distinct(preds$bootid)
  
  ## Just extract out the lat lon for each index
  smallset <- dat %>% 
    group_by(index) %>% 
    dplyr::slice(1) %>% 
    ungroup() %>%
    filter(index %in% unique(preds$index)) %>%
    dplyr::select(index, lon, lat)
  
  ## Just extract the saved descriptors of the cdfs, get ranks in terms of 
   ## the three cdf regions, and calculate uncertainty in group assignment
   ## based on each predicted pixel in the three dimensional rank space
  preds.s <- preds %>% 
    dplyr::select(bootid, index, cdf_x) %>% unnest(cdf_x) %>%
    mutate(
      cdf_middle  = get(mid) - get(lwr)
    , cdf_upper   = 1 - get(upr)
    ) %>% rename(cdf_lower = !!sym(lwr)) %>% 
    dplyr::select(
      bootid, index, cdf_lower, cdf_middle, cdf_upper
    ) %>%
    pivot_longer(-c(bootid, index)) %>% 
    group_by(name, bootid) %>%
    arrange(value) %>%
    mutate(rank_order = seq(n())) %>%
    mutate(rank_order = rank_order / max(rank_order)) %>%
    dplyr::select(-value) %>%
    ungroup() %>%
    pivot_wider(names_from = name, values_from = rank_order) %>%
     mutate(
      grouping = ifelse(cdf_middle >= mid_cutoff_upr, 1, 0) ## Endemic
    , grouping = ifelse(cdf_middle < mid_cutoff_upr & cdf_middle >= mid_cutoff_lwr, 2, grouping) ## Intermediate
    , grouping = ifelse(cdf_middle < mid_cutoff_lwr & cdf_upper >= upr_cutoff, 3, grouping) ## Epidemic High Mean
    , grouping = ifelse(cdf_middle < mid_cutoff_lwr & cdf_upper < upr_cutoff, 4, grouping)  ## Epidemic Low Mean
    ) %>%
    group_by(index, grouping) %>%
    summarize(nn = n()) %>%
    ungroup() %>%
    group_by(index) %>%
    mutate(prop_n = nn / nboot) %>%
    mutate(grouping_w = weighted.mean(grouping, prop_n)) %>%
    mutate(has2 = ifelse(any(grouping == 2), 1, 0)) %>%
    filter(prop_n == max(prop_n)) %>%
    left_join(smallset) %>%
    mutate(
      cert_level = ifelse(prop_n >= high_cert_cutoff, 1, 2)
    , cert_level = ifelse(prop_n <= low_cert_cutoff, 3, cert_level)
    ) %>%
    mutate(cat_unc = paste(grouping, cert_level, sep = "_"))
  
  ## Build the color pallete 
  base5      <- c("seagreen2", "#65A369", "#AA718E", "orchid3", "firebrick3")
  cats       <- c("Endemic", "Intermediate-Endemic", "Intermediate-Epidemic", "Epidemic - Low", "Epidemic - High")
  unc_levels <- c("1", "2", "3")
  
  pal_mat       <- cbind(low  = base5, med = base5, high = base5)
  pal_mat[1, 2] <- colorspace::desaturate(pal_mat[1, 2], 0.5)
  pal_mat[1, 3] <- colorspace::desaturate(pal_mat[1, 3], 0.8)
  pal_mat[4, 2] <- colorspace::desaturate(pal_mat[4, 2], 0.5)
  pal_mat[4, 3] <- colorspace::desaturate(pal_mat[4, 3], 0.8)
  pal_mat[5, 2] <- colorspace::desaturate(pal_mat[5, 2], 0.5)
  pal_mat[5, 3] <- colorspace::desaturate(pal_mat[5, 3], 0.8)
  
  pal_mat[2, 1] <- colorspace::desaturate(pal_mat[2, 1], 0.8)
  pal_mat[2, 2] <- colorspace::desaturate(pal_mat[2, 2], 0.8)
  pal_mat[2, 3] <- colorspace::desaturate(pal_mat[2, 3], 0.8)
  pal_mat[3, 1] <- colorspace::desaturate(pal_mat[3, 1], 0.6)
  pal_mat[3, 2] <- colorspace::desaturate(pal_mat[3, 2], 0.6)
  pal_mat[3, 3] <- colorspace::desaturate(pal_mat[3, 3], 0.6)
  
  pal_mat[2, 1] <- colorspace::lighten(pal_mat[2, 1], 0.3)
  pal_mat[2, 2] <- colorspace::lighten(pal_mat[2, 2], 0.3)
  pal_mat[2, 3] <- colorspace::lighten(pal_mat[2, 3], 0.3)
  pal_mat[3, 1] <- colorspace::lighten(pal_mat[3, 1], 0.3)
  pal_mat[3, 2] <- colorspace::lighten(pal_mat[3, 2], 0.3)
  pal_mat[3, 3] <- colorspace::lighten(pal_mat[3, 3], 0.3)
  
  rownames(pal_mat) <- cats
  
  pal_vec        <- as.vector(pal_mat)
  names(pal_vec) <- as.vector(outer(cats, unc_levels, paste, sep = "_"))
  
  legend_df <- pal_mat %>% as.data.frame() %>% mutate(Category = rownames(.)) %>% 
    pivot_longer(-Category, names_to = "Uncertainty", values_to = "Color") %>%
    mutate(Uncertainty = factor(Uncertainty, levels = c("low", "med", "high")))
  
  gg.2 <- ggplot(legend_df, aes(x = Uncertainty, y = Category, fill = Color)) +
    geom_tile() +
    scale_fill_identity() +
    labs(x = "Uncertainty", y = "Category") +
    theme_minimal() +
    ylab("Transmission Regime")
  
  ## further adjustment to clusters for intermediate colors
  adj_pred_clust <- preds.s %>% 
    ungroup( ) %>% 
    mutate(grouping = ifelse(grouping == 2, ifelse(grouping_w > 2, 2.5, 1.5), grouping)) %>%
    mutate(
      grouping = plyr::mapvalues(
        grouping
        , from = c(1.0, 1.5, 2.5, 3.0, 4.0)
        , to   = c("Endemic", "Intermediate-Endemic", "Intermediate-Epidemic", "Epidemic - High", "Epidemic - Low")
      ) %>% factor(., levels = c("Endemic", "Intermediate-Endemic", "Intermediate-Epidemic", "Epidemic - High", "Epidemic - Low")) 
    ) %>% mutate(cat_unc = interaction(grouping, cert_level, sep = "_"))
  
gg.1 <- adj_pred_clust %>% { 
    ggplot(., aes(lon, lat)) + 
      geom_tile(aes(fill = cat_unc), colour = NA) + 
      scale_fill_manual(values = pal_vec, name = "Category × uncertainty") +
      theme_minimal() +
      theme(legend.position = "none")
  }
  
  return(
    tibble(
      predictions = adj_pred_clust %>% list()
    , map.gg      = gg.1 %>% list()
    , legend.gg   = gg.2 %>% list()
    )
  )
  
}

## Similar to above function, but use the full CDF
predict_clusters_from_full <- function(
    preds, dat
  , lwr, mid, upr
  , rank_lwr, rank_mid, rank_upr
  ) {
  
  lwr_dens <- preds %>% group_by(index) %>% filter(Prediction == lwr[2]) %>% 
    dplyr::select(-Prediction) %>% ungroup() %>%
    mutate(density = "lwr", .after = "index") 
  mid_dens <- preds %>% group_by(index) %>% filter(Prediction >= mid[1], Prediction <= mid[2]) %>%
    filter(Prediction %in% c(min(Prediction), max(Prediction))) %>%
    arrange(Prediction, .by_group = TRUE) %>%
    summarize(across(matches("^\\d+$"), ~ .x[2] - .x[1])) %>%
    mutate(density = "mid", .after = "index")
  upr_dens <- preds %>% group_by(index) %>% filter(Prediction >= upr[1], Prediction <= upr[2]) %>%
    filter(Prediction %in% c(min(Prediction), max(Prediction))) %>%
    arrange(Prediction, .by_group = TRUE) %>%
    summarize(across(matches("^\\d+$"), ~ .x[2] - .x[1])) %>%
    mutate(density = "upr", .after = "index")
  
  lwr_dens_rank <- lwr_dens %>% mutate(across(matches("^\\d+$"), rank)) %>%
    mutate(across(matches("^\\d+$"), ~./n()))
  mid_dens_rank <- mid_dens %>% mutate(across(matches("^\\d+$"), rank)) %>%
    mutate(across(matches("^\\d+$"), ~./n()))
  upr_dens_rank <- upr_dens %>% mutate(across(matches("^\\d+$"), rank)) %>%
    mutate(across(matches("^\\d+$"), ~./n()))
  
  ## Just extract out the lat lon for each index
  smallset <- dat %>% 
    group_by(index) %>% 
    dplyr::slice(1) %>% 
    ungroup() %>%
    filter(index %in% unique(preds$index)) %>%
    dplyr::select(index, lon, lat)
  
  ## loop over the bootstraps to get the groupings
   ## NOTE: Specific criteria used here
  bootnames   <- names(preds)[-c(1:2)]
  all_indices <- tibble(index = unique(preds$index))
  
  predicted_clusters <- purrr::map(seq_along(bootnames), .f = function(i) {
    
    lwr_meets_criteria <- lwr_dens %>% 
      dplyr::select(index, density, !!bootnames[i]) %>%
      filter(get(bootnames[i]) > 0.40) %>%
      mutate(!!bootnames[i] := 1) %>%
      rename(lwr = !!bootnames[i]) %>%
      dplyr::select(-density)
    mid_meets_criteria <- mid_dens %>% 
      dplyr::select(index, density, !!bootnames[i]) %>%
      filter(get(bootnames[i]) > 0.25) %>%
      mutate(!!bootnames[i] := 3) %>%
      rename(mid = !!bootnames[i]) %>%
      dplyr::select(-density)
    upr_meets_criteria <- upr_dens %>% 
      dplyr::select(index, density, !!bootnames[i]) %>%
      filter(get(bootnames[i]) > 0.10) %>%
      mutate(!!bootnames[i] := 2) %>%
      rename(upr = !!bootnames[i]) %>%
      dplyr::select(-density)
    
    raw_groups <- all_indices %>%
      left_join(lwr_meets_criteria) %>%
      left_join(mid_meets_criteria) %>%
      left_join(upr_meets_criteria) %>%
      mutate(grouping = pmax(lwr, mid, upr, na.rm = TRUE)) %>%
      mutate(grouping = ifelse(is.na(grouping), 4, grouping))
    
    lwr_rank_meets_criteria <- lwr_dens_rank %>% 
      dplyr::select(index, density, !!bootnames[i]) %>%
      filter(get(bootnames[i]) > 0.80) %>%
      mutate(!!bootnames[i] := 1) %>%
      rename(lwr = !!bootnames[i]) %>%
      dplyr::select(-density)
    mid_rank_meets_criteria <- mid_dens_rank %>% 
      dplyr::select(index, density, !!bootnames[i]) %>%
      filter(get(bootnames[i]) > 0.80) %>%
      mutate(!!bootnames[i] := 3) %>%
      rename(mid = !!bootnames[i]) %>%
      dplyr::select(-density)
    upr_rank_meets_criteria <- upr_dens_rank %>% 
      dplyr::select(index, density, !!bootnames[i]) %>%
      filter(get(bootnames[i]) > 0.80) %>%
      mutate(!!bootnames[i] := 2) %>%
      rename(upr = !!bootnames[i]) %>%
      dplyr::select(-density)
      
    rank_groups <- all_indices %>%
      left_join(lwr_rank_meets_criteria) %>%
      left_join(mid_rank_meets_criteria) %>%
      left_join(upr_rank_meets_criteria) %>%
      mutate(grouping = pmax(lwr, mid, upr, na.rm = TRUE)) %>%
      mutate(grouping = ifelse(is.na(grouping), 4, grouping)) 
    
    return(
      tibble(
        bootid      = bootnames[i]
      , raw_groups  = raw_groups %>% list()
      , rank_groups = rank_groups %>% list()
      )
    )
    
  }) %>%
    bind_rows()
  
  return(predicted_clusters)
  
}

predict_clusters_just_plot <- function(preds, aoa) {
  
  preds %<>% left_join(aoa %>% dplyr::select(index, aoa_flag))
  
  ## Build the color pallete 
  base5      <- c("seagreen2", "#65A369", "#AA718E", "orchid3", "firebrick3")
  cats       <- c("Endemic", "Intermediate-Endemic", "Intermediate-Epidemic", "Epidemic - Low", "Epidemic - High")
  unc_levels <- c("1", "2", "3")
  
  pal_mat       <- cbind(low  = base5, med = base5, high = base5)
  pal_mat[1, 2] <- colorspace::desaturate(pal_mat[1, 2], 0.5)
  pal_mat[1, 3] <- colorspace::desaturate(pal_mat[1, 3], 0.8)
  pal_mat[4, 2] <- colorspace::desaturate(pal_mat[4, 2], 0.5)
  pal_mat[4, 3] <- colorspace::desaturate(pal_mat[4, 3], 0.8)
  pal_mat[5, 2] <- colorspace::desaturate(pal_mat[5, 2], 0.5)
  pal_mat[5, 3] <- colorspace::desaturate(pal_mat[5, 3], 0.8)
  
  pal_mat[2, 1] <- colorspace::desaturate(pal_mat[2, 1], 0.8)
  pal_mat[2, 2] <- colorspace::desaturate(pal_mat[2, 2], 0.8)
  pal_mat[2, 3] <- colorspace::desaturate(pal_mat[2, 3], 0.8)
  pal_mat[3, 1] <- colorspace::desaturate(pal_mat[3, 1], 0.6)
  pal_mat[3, 2] <- colorspace::desaturate(pal_mat[3, 2], 0.6)
  pal_mat[3, 3] <- colorspace::desaturate(pal_mat[3, 3], 0.6)
  
  pal_mat[2, 1] <- colorspace::lighten(pal_mat[2, 1], 0.3)
  pal_mat[2, 2] <- colorspace::lighten(pal_mat[2, 2], 0.3)
  pal_mat[2, 3] <- colorspace::lighten(pal_mat[2, 3], 0.3)
  pal_mat[3, 1] <- colorspace::lighten(pal_mat[3, 1], 0.3)
  pal_mat[3, 2] <- colorspace::lighten(pal_mat[3, 2], 0.3)
  pal_mat[3, 3] <- colorspace::lighten(pal_mat[3, 3], 0.3)
  
  rownames(pal_mat) <- cats
  
  pal_vec        <- as.vector(pal_mat)
  names(pal_vec) <- as.vector(outer(cats, unc_levels, paste, sep = "_"))
  
  legend_df <- pal_mat %>% as.data.frame() %>% mutate(Category = rownames(.)) %>% 
    pivot_longer(-Category, names_to = "Uncertainty", values_to = "Color") %>%
    mutate(Uncertainty = factor(Uncertainty, levels = c("low", "med", "high")))
  
  gg.2 <- ggplot(legend_df, aes(x = Uncertainty, y = Category, fill = Color)) +
    geom_tile() +
    scale_fill_identity() +
    labs(x = "Uncertainty", y = "Category") +
    theme_minimal() +
    ylab("Transmission Regime")
  
  preds %<>% 
    mutate(
      cat_unc = as.character(cat_unc)
    , aoa_flag = as.character(aoa_flag)
    , cat_unc = ifelse(aoa_flag == 0, "Outside of AOA", cat_unc))
  
  pal_vec2 <- c(pal_vec, c("Outside of AOA" = "#000000"))
  
  gg.1 <- preds %>% { 
    ggplot(., aes(lon, lat)) + 
      geom_tile(aes(fill = cat_unc), colour = NA) + 
      scale_fill_manual(values = pal_vec2, name = "Category × uncertainty") +
      theme_minimal() +
      theme(legend.position = "none") +
      xlab("Longitude") + ylab("Latitude")
  }
  
  return(
    tibble(
        map.gg      = gg.1 %>% list()
      , legend.gg   = gg.2 %>% list()
    )
  )
  
}
