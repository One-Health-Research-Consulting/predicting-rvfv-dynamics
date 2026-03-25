## Colors don't become more faint, they become more grey 

tar_load(prepared_predictions_map); tar_load(Africa_covariate_set); tar_load(africa_regions)

predict_clusters <- function(preds, dat, lwr, mid, upr,
                             mid_cutoff_upr, mid_cutoff_lwr, upr_cutoff, lwr_cutoff_l, lwr_cutoff_h,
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
    #    grouping = ifelse(cdf_middle >= mid_cutoff_upr & cdf_lower < lwr_cutoff_l & cdf_upper < upr_cutoff, 1, 0)
    #  , grouping = ifelse(cdf_lower > lwr_cutoff_h & cdf_upper >= upr_cutoff, 3, grouping)
    #  , grouping = ifelse(cdf_upper < upr_cutoff & cdf_middle < mid_cutoff_upr, 4, grouping)
    #  , grouping = ifelse(grouping == 0, 2, grouping)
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

ramp <- colorRamp(c("seagreen3", "firebrick3"))
midval <- ramp(0.5)
rgb(midval[1], midval[2], midval[3], maxColorValue = 255)
"#887953"

ramp <- colorRamp(c("seagreen3", "#887953"))
midval <- ramp(0.5)
rgb(midval[1], midval[2], midval[3], maxColorValue = 255)
"#65A369"

ramp <- colorRamp(c("orchid3", "#887953"))
midval <- ramp(0.5)
rgb(midval[1], midval[2], midval[3], maxColorValue = 255)
"#AA718E"

use5 <- TRUE

if (!use5) {
  base4      <- c("seagreen4", "#7D583E", "orchid3", "firebrick3")
  cats       <- c("Endemic", "Intermediate", "Epidemic - Low", "Epidemic - High")
  unc_levels <- c("1", "2", "3")
} else {
  base5      <- c("seagreen2", "#65A369", "#AA718E", "orchid3", "firebrick3")
  cats       <- c("Endemic", "Intermediate-Endemic", "Intermediate-Epidemic", "Epidemic - Low", "Epidemic - High")
  unc_levels <- c("1", "2", "3")
}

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

ggplot(legend_df, aes(x = Uncertainty, y = Category, fill = Color)) +
  geom_tile() +
  scale_fill_identity() +
  labs(x = "Uncertainty", y = "Category") +
  theme_minimal() +
  #scale_x_discrete(labels = c("Low", "Medium", "High")) +
  #scale_y_discrete(labels = c("Endemic", "Intermediate", "Epidemic - High", "Epidemic - Low")) +
  ylab("Transmission Regime")

pred_clust <- predict_clusters(
    preds            = prepared_predictions_map %>% dplyr::select(bootid, index, cdf_x)
  , dat              = Africa_covariate_set
  , lwr              = "cdf_10"
  , mid              = "cdf_50"
  , upr              = "cdf_50"
  , mid_cutoff_upr   = 0.8
  , mid_cutoff_lwr   = 0.2
  , lwr_cutoff_l     = 0.5
  , lwr_cutoff_h     = 0.4
  , upr_cutoff       = 0.75
  , high_cert_cutoff = 0.9
  , low_cert_cutoff  = 0.7
  , color_pal        = "Dark 2"
  , soften_mid       = 0.30
  , soften_high      = 0.80)

adj_pred_clust <- pred_clust$predictions[[1]] %>% 
  ungroup( ) %>% 
  mutate(grouping = ifelse(grouping == 2, ifelse(grouping_w > 2, 2.5, 1.5), grouping)) %>%
  mutate(
  grouping = plyr::mapvalues(
    grouping
  , from = c(1.0, 1.5, 2.5, 3.0, 4.0)
  , to   = c("Endemic", "Intermediate-Endemic", "Intermediate-Epidemic", "Epidemic - High", "Epidemic - Low")
  ) %>% factor(., levels = c("Endemic", "Intermediate-Endemic", "Intermediate-Epidemic", "Epidemic - High", "Epidemic - Low")) 
) %>% mutate(cat_unc = interaction(grouping, cert_level, sep = "_"))

adj_pred_clust %>% group_by(grouping) %>% summarize(n())

adj_pred_clust %>% { 
  ggplot(., aes(lon, lat)) + 
    geom_tile(aes(fill = cat_unc), colour = NA) + 
    scale_fill_manual(values = pal_vec, name = "Category × uncertainty") +
    theme_minimal() +
    theme(legend.position = "none")
}

{
  poly_sf <- africa_regions
  pts_df  <- adj_pred_clust %>% ungroup()
  
  pts_sf <- st_as_sf(
    pts_df,
    coords = c("lon", "lat"),
    crs = 4326,
    remove = FALSE)
  
  poly_sf <- poly_sf %>%
    filter(st_geometry_type(.) %in% c("POLYGON", "MULTIPOLYGON")) %>%
    filter(!st_is_empty(.)) %>%
    st_make_valid()
  
  pts_sf <- st_transform(pts_sf, st_crs(poly_sf))
  
  pts_country <- st_join(
    pts_sf,
    poly_sf %>% select(country),
    join = st_intersects,
    left = TRUE)
  
  result <- pts_country %>% st_drop_geometry()
}

result %>% filter(country == "MOZ") %>% { 
  ggplot(., aes(lon, lat)) + 
    geom_tile(aes(fill = cat_unc), colour = NA) + 
    scale_fill_manual(values = pal_vec, name = "Category × uncertainty") +
    theme_minimal() +
    theme(legend.position = "none")
}

result %>% filter(country == "KEN") %>% { 
  ggplot(., aes(lon, lat)) + 
    geom_tile(aes(fill = cat_unc), colour = NA) + 
    scale_fill_manual(values = pal_vec, name = "Category × uncertainty") +
    theme_minimal() +
    theme(legend.position = "none") +
    geom_point(data = data.frame(lat = 0, lon = 39), colour = "black", size = 3) +
    geom_rect(
      ymin = 0 - 2,
      ymax = 0 + 2,
      xmin = 39 - 1,
      xmax = 39 + 1,
      fill = NA,
      color = "black",
      linewidth = 1
    )
}

result %>% filter(country == "KEN") %>% { 
  ggplot(., aes(lon, lat)) + 
    geom_tile(aes(fill = cat_unc), colour = NA) + 
    scale_fill_manual(values = pal_vec, name = "Category × uncertainty") +
    theme_minimal() +
    theme(legend.position = "none") +
    geom_point(data = data.frame(lat = 0, lon = 37), colour = "black", size = 3) +
    geom_rect(
      ymin = 0 - 2,
      ymax = 0 + 2,
      xmin = 37 - 1,
      xmax = 37 + 1,
      fill = NA,
      color = "black",
      linewidth = 1
    ) +
    geom_point(data = data.frame(lat = 0, lon = 39), colour = "black", size = 3) +
    geom_rect(
      ymin = 0 - 2,
      ymax = 0 + 2,
      xmin = 39 - 1,
      xmax = 39 + 1,
      fill = NA,
      color = "black",
      linewidth = 1
    )
}

result %>% filter(country == "MRT") %>% { 
  ggplot(., aes(lon, lat)) + 
    geom_tile(aes(fill = cat_unc), colour = NA) + 
    scale_fill_manual(values = pal_vec, name = "Category × uncertainty") +
    theme_minimal() +
    theme(legend.position = "none")
}


## Histograms with smoothed cdfs

cdf_to_smooth_pdf <- function(df_one_model, n_grid = 1000) {
  df_one_model <- df_one_model %>%
    arrange(x) %>%
    mutate(
      x = as.numeric(x),
      cdf = as.numeric(cdf)
    ) %>%
    distinct(x, .keep_all = TRUE)
  
  # monotone spline through the CDF
  sf <- splinefun(
    x = df_one_model$x,
    y = df_one_model$cdf,
    method = "monoH.FC"
  )
  
  x_grid <- seq(0, 1, length.out = n_grid)
  pdf <- sf(x_grid, deriv = 1)
  
  # numerical cleanup for presentation
  pdf <- pmax(pdf, 0)
  
  dx <- x_grid[2] - x_grid[1]
  area <- sum(pdf) * dx
  if (area > 0) pdf <- pdf / area
  
  tibble(
    x = x_grid,
    pdf = pdf
  )
}

pred_pdf_smooth <- tf.f.f %>%
  rename(x = Prediction) %>%
  group_by(bootid) %>%
  group_modify(~ cdf_to_smooth_pdf(.x, n_grid = 1000)) %>%
  ungroup()

model_pdf_smooth <- model_hist_overlay %>%
  group_by(model) %>%
  arrange(x_mid, .by_group = TRUE) %>%
  group_modify(~{
    fit <- loess(pdf ~ x_mid, data = .x, span = 0.35, degree = 1)
    out <- .x
    out$pdf_smooth <- pmax(predict(fit, newdata = out$x_mid), 0)
    
    # renormalize
    dx <- unique(diff(out$x_mid))[1]
    out$pdf_smooth <- out$pdf_smooth / sum(out$pdf_smooth * dx)
    out
  }) %>%
  ungroup()

ggplot() +
  geom_histogram(
    data = df,
    aes(x = Seroprevalence, y = after_stat(density)),
    bins = 25,
    fill = "grey80",
    color = "white",
    linewidth = 0.3
  ) +
  geom_density(
    data = df,
    aes(x = Seroprevalence),
    color = "red",
    linewidth = 1.2,
    adjust = 1.0
  ) +
  geom_step(data = model_hist_overlay,
            aes(x = x_left, y = pdf, group = bootid),
            color = "black", alpha = 0.5, linewidth = 0.8) +
  coord_cartesian(xlim = c(0, 1)) +
  labs(
    x = "Seroprevalence",
    y = "Density"
  ) +
  theme_bw()







