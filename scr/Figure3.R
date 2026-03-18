### Beautifies the output of predict_clusters for the main map figures

tar_load(predicted_clusters)
tar_load(Africa_covariate_set); tar_load(africa_regions)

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

adj_pred_clust <- pred_clust$predictions[[1]] %>% 
  ungroup( ) %>% 
  mutate(
    grouping = ifelse(grouping == 2, ifelse(
      grouping_w > 2, 2.5, 1.5 
    ), grouping)
  ) %>%
  mutate(
    grouping = plyr::mapvalues(
      grouping
      , from = c(1.0, 1.5, 2.5, 3.0, 4.0)
      , to   = c("Endemic", "Intermediate-Endemic", "Intermediate-Epidemic", "Epidemic - High", "Epidemic - Low")
    ) %>% factor(., levels = c("Endemic", "Intermediate-Endemic", "Intermediate-Epidemic", "Epidemic - High", "Epidemic - Low")) 
  ) %>% mutate(
    cat_unc = interaction(grouping, cert_level, sep = "_")
  )

adj_pred_clust <- readRDS("outputs/tempbootpred_for_export.Rds")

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
    theme(legend.position = "none")
}

result %>% filter(country == "MRT") %>% { 
  ggplot(., aes(lon, lat)) + 
    geom_tile(aes(fill = cat_unc), colour = NA) + 
    scale_fill_manual(values = pal_vec, name = "Category × uncertainty") +
    theme_minimal() +
    theme(legend.position = "none")
}
