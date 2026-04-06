## Make a pdf figure stack for every country

predclust      <- readRDS("outputs/saved_from_sycorax/clusters_25_50_0.8_0.2_0.5_0.80_0.65.Rds")
adj_pred_clust <- predclust$predictions[[1]]
tar_load(Africa_covariate_set)
tar_load(africa_regions)
tar_load(model_data_updated)
tar_load(preds_with_fits_boot_adj)
tar_load(partially_cleaned_data)
tar_load(fitting_scale)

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
{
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
}

allcountries <- result %>% filter(!is.na(country)) %>% pull(country) %>% unique()
maplist <- vector("list", length(allcountries))

countrycodes <- read.csv("data/africa_country_codes.csv")

for (i in seq_along(allcountries)) {
  
  focal_country <- allcountries[i]
  longname      <- countrycodes %>% filter(Country == focal_country) %>% pull(Country_Name)
  
  gg.map <- result %>% filter(country == focal_country) %>% {
    ggplot(., aes(lon, lat)) + 
      geom_tile(aes(fill = cat_unc), colour = NA) +
      scale_fill_manual(values = pal_vec, name = "Category × uncertainty") +
      theme_minimal() +
      theme(legend.position = "none") +
      ggtitle(longname)
  }
  
  maplist[[i]] <- gg.map
  
}

out_file  <- "outputs/paper_figures/all_countries.pdf"
dir.create(dirname(out_file), showWarnings = FALSE)

pdf(out_file, width = 7, height = 7)
for (p in seq_along(maplist)) {
  if (length(class(maplist[[p]])) > 2) {
    #grid::grid.newpage()
    grid::grid.draw(maplist[[p]])
  } else {
    print(maplist[[p]])
  }
}; dev.off()
