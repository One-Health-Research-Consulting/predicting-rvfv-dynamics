library(rnaturalearth)
africa_map <- ne_countries(scale = "medium", continent = "africa", returnclass = "sf")

train_data_with_fold_id %>%
  rename(Longitude = lon, Latitude = lat, N = case_wt) %>%
  mutate(N = as.numeric(N)) %>%
  dplyr::select(N, Longitude, Latitude, "fold_id") %>% {
    ggplot(.) + 
      geom_sf(data = africa_map, fill = "grey80", color = "black", size = 0.2) +
      geom_point(aes(Longitude, Latitude, colour = fold_id)) +
      guides(fill = FALSE) +
      xlab("Latitude") + 
      ylab("Longitude") +
      scale_y_continuous(limits = c(-37, 38)) +
      scale_color_discrete(name = "Fold")
  }

train_data_with_fold_id %>% { ggplot(., aes(lon, lat)) + geom_point(aes(colour = fold_id)) }