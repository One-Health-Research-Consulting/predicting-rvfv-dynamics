predict_clusters <- function(preds, dat, lwr, mid, upr,
                             mid_cutoff_upr, mid_cutoff_lwr, upr_cutoff,
                             high_cert_cutoff, low_cert_cutoff, color_pal, soften_mid, soften_high) {
  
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
      grouping = ifelse(cdf_middle >= mid_cutoff_upr, 1, 0)
    , grouping = ifelse(cdf_middle < mid_cutoff_upr & cdf_middle >= mid_cutoff_lwr, 2, grouping)
    , grouping = ifelse(cdf_middle < mid_cutoff_lwr & cdf_upper >= upr_cutoff, 3, grouping)
    , grouping = ifelse(cdf_middle < mid_cutoff_lwr & cdf_upper < upr_cutoff, 4, grouping)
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
  base4      <- colorspace::qualitative_hcl(4, palette = color_pal) 
  unc_levels <- c("1", "2", "3")
  pal_mat    <- cbind(low  = base4, med  = colorspace::lighten(base4, amount = soften_mid), high = colorspace::lighten(base4, amount = soften_high))
  cats       <- c("1", "2", "3", "4")
  rownames(pal_mat) <- cats
  pal_vec        <- as.vector(pal_mat)
  names(pal_vec) <- as.vector(outer(cats, unc_levels, paste, sep = "_"))
  
  #  "#E16A86" "#FE86A1" "#FFB9C6"
  #  "#909800" "#AAB33F" "#CBD369"
  #  "#00AD9A" "#43C6B2" "#6CE4D1"
  #  "#9183E6" "#AC9FFF" "#CCC5FF"
  
  gg.1 <- preds.s %>% { 
    ggplot(., aes(lon, lat)) + 
      geom_tile(aes(fill = cat_unc), colour = NA) + 
      scale_fill_manual(values = pal_vec, name = "Category × uncertainty") +
      theme_minimal() +
      theme(legend.position = "none")
  }
  
  legend_df <- pal_mat %>% as.data.frame() %>% mutate(Category = rownames(.)) %>% 
    pivot_longer(-Category, names_to = "Uncertainty", values_to = "Color") %>%
    mutate(Uncertainty = factor(Uncertainty, levels = c("low", "med", "high")))
  
  gg.2 <- ggplot(legend_df, aes(x = Uncertainty, y = Category, fill = Color)) +
    geom_tile() +
    scale_fill_identity() +
    labs(x = "Uncertainty", y = "Category") +
    theme_minimal() +
    scale_x_discrete(labels = c("Low", "Medium", "High")) +
    scale_y_discrete(labels = c("Endemic", "Intermediate", "Epidemic - High", "Epidemic - Low")) +
    ylab("Transmission Regime")
  
  return(
    tibble(
      predictions = preds.s %>% list()
      , map.gg      = gg.1 %>% list()
      , legend.gg   = gg.2 %>% list()
    )
  )
  
}

pred_clust <- predict_clusters(
    preds            = prepared_predictions_map %>% dplyr::select(bootid, index, cdf_x)
  , dat              = Africa_covariate_set
  , lwr              = "cdf_10"
  , mid              = "cdf_25"
  , upr              = "cdf_50"
  , mid_cutoff_upr   = 0.8
  , mid_cutoff_lwr   = 0.2
  , upr_cutoff       = 0.5
  , high_cert_cutoff = 0.75
  , low_cert_cutoff  = 0.25
  , color_pal        = "Dark 2"
  , soften_mid       = 0.30
  , soften_high      = 0.80)

preds.s %>% 
  group_by(index) %>%
  mutate(grouping_w = weighted.mean(grouping, prop_n))





ppm <- paste("outputs/predictions_final2/", list.files("outputs/predictions_final2"), sep = "")
ppm <- purrr::map(seq_along(ppm), .f = function(z) { read_parquet(ppm[z]) })
ppm <- bind_rows(ppm)

pred_clust <- predict_clusters(
  preds            = ppm %>% dplyr::select(bootid, index, contains("cdf")) %>% 
    dplyr::select(-cdf_mean, -cdf_var, cdf_second_moment) %>%
    nest(cdf_x = contains("cdf"))
  , dat              = Africa_covariate_set
  , lwr              = "cdf_10"
  , mid              = "cdf_25"
  , upr              = "cdf_50"
  , mid_cutoff_upr   = 0.8
  , mid_cutoff_lwr   = 0.2
  , upr_cutoff       = 0.5
  , high_cert_cutoff = 0.75
  , low_cert_cutoff  = 0.25
  , color_pal        = "Dark 2"
  , soften_mid       = 0.30
  , soften_high      = 0.80)


pred_clust <- predict_clusters(
  preds            = prepared_predictions_map %>% dplyr::select(bootid, index, cdf_x)
  , dat              = Africa_covariate_set
  , lwr              = "cdf_10"
  , mid              = "cdf_25"
  , upr              = "cdf_50"
  , mid_cutoff_upr   = 0.8
  , mid_cutoff_lwr   = 0.2
  , upr_cutoff       = 0.5
  , high_cert_cutoff = 0.75
  , low_cert_cutoff  = 0.25
  , color_pal        = "Dark 2"
  , soften_mid       = 0.30
  , soften_high      = 0.80)


pred_clust$map.gg





