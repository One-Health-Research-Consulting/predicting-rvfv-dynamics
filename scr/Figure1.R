library(rnaturalearth)
africa_map <- ne_countries(scale = "medium", continent = "africa", returnclass = "sf")

partially_cleaned_data$cleaned_data[[5]] %>%
  left_join(
    .
  , partially_cleaned_data$raw_data[[4]] %>%
    mutate(Country = plyr::mapvalues(
      Country
    , from = c("Burkina Faso", "Mayotte (French territory)", "Tanzania, United Republic of", "Gambia") 
    , to   = c("Burkina-Faso", "Mayotte", "Tanzania", "The Gambia"))
  )) %>%
  mutate(
    Longitude = ifelse(is.na(Country_Location), Longitude, lon)
  , Latitude  = ifelse(is.na(Country_Location), Latitude, lat)
  ) %>%
  dplyr::select(N, Longitude, Latitude, Seroprevalence, contains("_Location")) %>%
  pivot_longer(-c(N, Longitude, Latitude, Seroprevalence)) %>% 
  filter(!is.na(value)) %>%
  dplyr::select(-value) %>%
  rowwise() %>%
  mutate(name = gsub("_Location", "", name)) %>%
  mutate(Seroprevalence = sqrt(Seroprevalence), N = ifelse(N >= 2000, 2000, N)) %>% {
      ggplot(.) + 
        geom_sf(data = africa_map, fill = "grey80", color = "black", size = 0.2) +
        geom_point(aes(Longitude, Latitude, colour = Seroprevalence, size = N, shape = name)) +
        guides(fill = FALSE) +
        scale_colour_viridis_b(name = expression(sqrt(Seroprevalence)), breaks = seq(0.1, 1, by = 0.2)) +
        xlab("Latitude") + 
        ylab("Longitude") +
        scale_size_continuous(
          breaks = c(10, 100, 1000, 2000)
        , labels = c("10", "100", "1000", "2000+")
        , name = "Sample
Size") +
        scale_shape_manual(name = "Location
Precision", values = c(15, 17, 18, 19)) +
        scale_y_continuous(limits = c(-37, 38)) +
        guides(shape = guide_legend(override.aes = list(size = 4)))
    }


