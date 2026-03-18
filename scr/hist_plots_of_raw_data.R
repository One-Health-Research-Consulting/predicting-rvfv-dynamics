tar_load(partially_cleaned_data)

partially_cleaned_data$raw_data[[5]] %>% 
  filter(Species != "Human") %>%
  dplyr::select(Seroprevalence, Country) %>% 
  filter(Country %in% c("South Africa", "Mozambique", "Madagascar", "Kenya", "Mauritania", "Nigeria")) %>% {
    ggplot(., aes(x = Seroprevalence)) +
      geom_histogram() +
      facet_wrap(~Country, scales = "free")
  }

partially_cleaned_data$raw_data[[5]] %>% 
  filter(Species != "Human") %>%
  dplyr::select(Seroprevalence, Country, Longitude) %>% 
  filter(Country == "Kenya") %>%
  mutate(Location = ifelse(Longitude <= 37.5, "West", "East")) %>%
  filter(!is.na(Location)) %>%
  group_by(Location) %>%
  arrange(Seroprevalence) %>%
  mutate(emp_cdf = row_number() / n()) %>% {
    ggplot(., aes(Seroprevalence, emp_cdf)) + geom_line(aes(colour = Location)) +
      scale_colour_brewer(palette = "Dark2")
  }


