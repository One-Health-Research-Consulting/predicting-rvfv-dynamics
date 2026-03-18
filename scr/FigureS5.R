## load into pit_outcomes.R

library(rnaturalearth)
africa_map <- ne_countries(scale = "medium", continent = "africa", returnclass = "sf")

africa_map %>% {
    ggplot(.) + 
      geom_sf(fill = "grey80", color = "black", size = 0.2) +
      geom_point(
        data = sf_pts %>% left_join(df_test %>% dplyr::select(-pit, -block_id, -y)) %>% mutate(evapotrans_mean = 1)
        , aes(x = lon, y = lat, colour = pit), size = 1) +
    scale_colour_viridis_b(name = "PIT value", breaks = seq(0.1, 0.9, by = 0.1)) +
    xlab("Latitude") + 
    ylab("Longitude") +
    scale_y_continuous(limits = c(-37, 38))
}
