#' Determine clusters from all of the predictions
#'
#'
#' @title predict_clusters

#' @param preds prepared_predictions_map
#' @param dat Africa_covariate_set
#' @param lwr range for what seroprevalence value defines "low" seroprevalence values
#' @param mid range for what seroprevalence value defines "middle" seroprevalence values
#' @param upr range for what seroprevalence value defines "upper" seroprevalence values
#' @param lwr_dl density cutoff for portion of cdf in "lwr" (see above) for defining low epi prediction regime (see inside function)
#' @param lwr_dh density cutoff for portion of cdf in "lwr" (see above) for defining high epi prediction regime (see inside function)
#' @param mid_d density cutoff for portion of cdf in "mid" (see above) for defining prediction regimes (see inside function)
#' @param upr_d density cutoff for portion of cdf in "upr" (see above) for defining prediction regimes (see inside function)
#' @param lwr_rl similar to argument above but for pixel rank and not raw density within given seroprevalence range
#' @param lwr_rh similar to argument above but for pixel rank and not raw density within given seroprevalence range
#' @param mid_r similar to argument above but for pixel rank and not raw density within given seroprevalence range
#' @param upr_r similar to argument above but for pixel rank and not raw density within given seroprevalence range
#' @param high_cert_cutoff proportion of bootstraps in the same cluster above which the prediction is considered high certainty
#' @param mid_cert_cutoff proportion of bootstraps in the same cluster above which the prediction is considered mid certainty
#' @param low_cert_cutoff proportion of bootstraps in the same cluster below which the prediction is considered high UNcertainty
#' @return tibble of predictions and a map
#' @author Morgan Kain
#' @export

predict_clusters <- function(
    preds, dat
  , lwr, mid, upr
  , lwr_dl, lwr_dh, mid_d, upr_d
  , lwr_rl, lwr_rh, mid_r, upr_r
  , high_cert_cutoff, mid_cert_cutoff, low_cert_cutoff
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
  
  bootnames   <- names(preds)[-c(1:2)]
  all_indices <- tibble(index = unique(preds$index))
  breaks      <- seq(0, 1, by = 0.025)
  
  ## loop over the bootstraps to get the groupings
  ## NOTE: Specific criteria used here
  predicted_clusters <- purrr::map(seq_along(bootnames), .f = function(i) {
    
    convert_to_disc_pdf <- preds %>% 
      dplyr::select(index, Prediction, !!bootnames[i]) %>%
      rename(x = Prediction, cdf = !!bootnames[i]) %>%
      group_by(index) %>%
      do({
        cdf_at_breaks <- approx(.$x, .$cdf, xout = breaks, rule = 2)$y
        tibble(
            model = bootnames[i]
          , x_left = breaks[-length(breaks)]
          , x_right = breaks[-1]
          , x_mid = (breaks[-length(breaks)] + breaks[-1]) / 2
          , pdf = diff(cdf_at_breaks) / diff(breaks)
        )
      }) %>%
      ungroup() %>% 
      dplyr::select(index, x_mid, pdf)
    
    mode_at_0 <- convert_to_disc_pdf %>% 
      group_by(index) %>%
      filter(pdf == max(pdf)) %>%
      ungroup() %>%
      mutate(mode_at_0 = ifelse(x_mid == min(x_mid), 1, 0)) %>%
      dplyr::select(index, mode_at_0)
    
    raw_groups <- lwr_dens %>% dplyr::select(index, density, !!bootnames[i]) %>% 
      rbind(mid_dens %>% dplyr::select(index, density, !!bootnames[i])) %>% 
      rbind(upr_dens %>% dplyr::select(index, density, !!bootnames[i])) %>%
      group_by(index) %>%
      pivot_wider(names_from = density, values_from = !!bootnames[i]) %>%
      left_join(., mode_at_0) %>%
      mutate(
        grouping = ifelse(mid >= mid_d & mode_at_0 == 0, 4, ifelse(mid >= mid_d & mode_at_0 != 0, 3, 5)) ## Endemic or Intermediate
      , grouping = ifelse(mid < mid_d & lwr >= lwr_dl & upr <= upr_d, 1, grouping) ## Epidemic-Low
      , grouping = ifelse(mid < mid_d & lwr >= lwr_dh & upr >= upr_d, 2, grouping) ## Epidemic-High
      ) %>% 
      dplyr::select(-c(lwr, mid, upr)) %>%
      ungroup() %>%
      mutate(grouping = factor(grouping, levels = c(1, 2, 3, 4, 5))) %>%
      mutate(bootid = bootnames[i], .before = 1)
    
    rank_groups <- lwr_dens_rank %>% dplyr::select(index, density, !!bootnames[i]) %>%
      rbind(mid_dens_rank %>% dplyr::select(index, density, !!bootnames[i])) %>% 
      rbind(upr_dens_rank %>% dplyr::select(index, density, !!bootnames[i])) %>%
      group_by(index) %>%
      pivot_wider(names_from = density, values_from = !!bootnames[i]) %>%
      left_join(., mode_at_0) %>%
      mutate(
        grouping = ifelse(mid >= mid_r & mode_at_0 == 0, 4, ifelse(mid >= mid_r & mode_at_0 != 0, 3, 5)) ## Endemic or Intermediate
      , grouping = ifelse(mid < mid_r & lwr >= lwr_rl & upr <= upr_r, 1, grouping) ## Epidemic-Low
      , grouping = ifelse(mid < mid_r & lwr >= lwr_rh & upr >= upr_r, 2, grouping) ## Epidemic-High
      ) %>% 
      dplyr::select(-c(lwr, mid, upr)) %>%
      ungroup() %>%
      mutate(grouping = factor(grouping, levels = c(1, 2, 3, 4, 5))) %>%
      mutate(bootid = bootnames[i], .before = 1)

    return(
      tibble(
        bootid      = bootnames[i]
      , raw_groups  = raw_groups  %>% left_join(., smallset) %>% list()
      , rank_groups = rank_groups %>% left_join(., smallset) %>% list()
      )
    )
    
  }) %>%
    bind_rows()
  
  nboot <- nrow(predicted_clusters)
  
  base5      <- c("seagreen2", "#65A369", "#AAAAAA", "orchid3", "firebrick3")
  cats       <- c("Endemic-Strong", "Endemic", "Uncertain", "Epidemic-Low", "Epidemic-High")
  unc_levels <- c("1", "2", "3")
  
  raw_preds_with_uncer <- predicted_clusters %>%
    dplyr::select(raw_groups) %>%
    unnest(raw_groups) %>%
    group_by(index, grouping) %>%
    summarize(nn = n()) %>%
    ungroup() %>%
    group_by(index) %>%
    mutate(prop_n = nn / nboot) %>%
    filter(prop_n == max(prop_n)) %>%
    left_join(smallset) %>%
    mutate(
      cert_level = ifelse(prop_n >= high_cert_cutoff, 1, 2)
    , cert_level = ifelse(prop_n <= mid_cert_cutoff, 3, cert_level)
    , cert_level = ifelse(prop_n < low_cert_cutoff, 4, cert_level)
    ) %>%
    ungroup() %>%
    mutate(grouping = ifelse(cert_level == 4, 5, grouping)) %>%
    mutate(
      grouping = plyr::mapvalues(
        grouping
        , from = c(1, 2, 3, 4, 5)
        , to   = c("Epidemic-Low", "Epidemic-High", "Endemic", "Endemic-Strong", "Uncertain")
      ) %>% factor(., levels = c("Epidemic-Low", "Epidemic-High", "Endemic", "Endemic-Strong", "Uncertain"))) %>% 
    mutate(cat_unc = interaction(grouping, cert_level, sep = "_"))
  
  rank_preds_with_uncer <- predicted_clusters %>%
    dplyr::select(rank_groups) %>%
    unnest(rank_groups) %>%
    group_by(index, grouping) %>%
    summarize(nn = n()) %>%
    ungroup() %>%
    group_by(index) %>%
    mutate(prop_n = nn / nboot) %>%
    filter(prop_n == max(prop_n)) %>%
    left_join(smallset) %>%
    mutate(
      cert_level = ifelse(prop_n >= high_cert_cutoff, 1, 2)
    , cert_level = ifelse(prop_n <= mid_cert_cutoff, 3, cert_level)
    , cert_level = ifelse(prop_n < low_cert_cutoff, 4, cert_level)
    ) %>%
    ungroup() %>%
    mutate(grouping = ifelse(cert_level == 4, 5, grouping)) %>%
    mutate(
      grouping = plyr::mapvalues(
        grouping
      , from = c(1, 2, 3, 4, 5)
      , to   = c("Epidemic-Low", "Epidemic-High", "Endemic", "Endemic-Strong", "Uncertain")
      ) %>% factor(., levels = c("Epidemic-Low", "Epidemic-High", "Endemic", "Endemic-Strong", "Uncertain"))) %>% 
    mutate(cat_unc = interaction(grouping, cert_level, sep = "_"))
  
  pal_mat       <- cbind(low  = base5, med = base5, high = base5)
  pal_mat[1, 2] <- colorspace::desaturate(pal_mat[1, 2], 0.5)
  pal_mat[1, 3] <- colorspace::desaturate(pal_mat[1, 3], 0.8)
  pal_mat[2, 2] <- colorspace::desaturate(pal_mat[1, 2], 0.5)
  pal_mat[2, 3] <- colorspace::desaturate(pal_mat[1, 3], 0.8)
  pal_mat[4, 2] <- colorspace::desaturate(pal_mat[4, 2], 0.5)
  pal_mat[4, 3] <- colorspace::desaturate(pal_mat[4, 3], 0.8)
  pal_mat[5, 2] <- colorspace::desaturate(pal_mat[5, 2], 0.5)
  pal_mat[5, 3] <- colorspace::desaturate(pal_mat[5, 3], 0.8)
  
  pal_mat[3, 1] <- colorspace::desaturate(pal_mat[3, 1], 0.6)
  pal_mat[3, 2] <- colorspace::desaturate(pal_mat[3, 2], 0.6)
  pal_mat[3, 3] <- colorspace::desaturate(pal_mat[3, 3], 0.6)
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
  
  gg.1A <- raw_preds_with_uncer %>% { 
    ggplot(., aes(lon, lat)) + 
      geom_tile(aes(fill = cat_unc), colour = NA) + 
      scale_fill_manual(values = pal_vec, name = "Category × uncertainty") +
      theme_minimal() +
      theme(legend.position = "none")
  }
    
  gg.1B <- rank_preds_with_uncer %>% { 
    ggplot(., aes(lon, lat)) + 
      geom_tile(aes(fill = cat_unc), colour = NA) + 
      scale_fill_manual(values = pal_vec, name = "Category × uncertainty") +
      theme_minimal() +
      theme(legend.position = "none")
  }
  
  return(
    tibble(
      raw_preds_with_uncer  = raw_preds_with_uncer %>% list()
    , rank_preds_with_uncer = rank_preds_with_uncer %>% list()
    , gg.legend             = gg.2 %>% list()
    , gg.raw                = gg.1A %>% list()
    , gg.rank               = gg.1B %>% list()
    )
  )
  
}

## Function for just plotting used for just supplemental figures (see scr/Figure_SXX.R)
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
