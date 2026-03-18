## Second step in making ternary plots for presentations

for_ternary.b %>% 
  mutate(
    cdf_middle_s = round(cdf_middle / (cdf_middle + cdf_upper + cdf_lower), 4)
    , cdf_upper_s  = round(cdf_upper / (cdf_middle + cdf_upper + cdf_lower), 4)
    , cdf_lower_s  = round(cdf_lower / (cdf_middle + cdf_upper + cdf_lower), 4)
  ) %>%
  mutate(
    grouping = ifelse(cdf_middle_s >= 0.7000, 1, 0)
    , grouping = ifelse(cdf_middle_s <= 0.7000 & cdf_middle_s >= 0.3000 & cdf_upper_s <= 0.3000 & cdf_lower_s <= 0.7000, 2, grouping)
    , grouping = ifelse(cdf_middle_s <= 0.7000 & cdf_middle_s >= 0.3000 & cdf_upper_s >= 0.3000 & cdf_lower_s <= 0.7000, 3, grouping)
    , grouping = ifelse(cdf_middle_s <= 0.3000 & cdf_upper_s <= 0.3000 & cdf_lower_s >= 0.7000, 4, grouping)
    , grouping = ifelse(cdf_middle_s <= 0.3000 & cdf_upper_s >= 0.3000 & cdf_lower_s >= 0.7000, 5, grouping)
  ) 

for_ternary.b %<>% 
  mutate(
      grouping = ifelse(cdf_middle >= 0.8000, 1, 0)
    , grouping = ifelse(cdf_middle < 0.8000 & cdf_middle >= 0.3000 & cdf_upper >= 0.5000, 2, grouping)
    , grouping = ifelse(cdf_middle < 0.8000 & cdf_middle >= 0.3000 & cdf_upper < 0.5000, 3, grouping)
    , grouping = ifelse(cdf_middle < 0.3000 & cdf_upper >= 0.5000, 4, grouping)
    , grouping = ifelse(cdf_middle < 0.3000 & cdf_upper < 0.5000, 5, grouping)
  )

ggtern::ggtern(
  data = df %>% filter(bootid == 1),
  mapping = ggtern::aes(x = A, y = B, z = C)  # IMPORTANT: ggtern::aes()
) +
  # Points colored by group (color scale is ggplot2)
  ggplot2::geom_point(
    #mapping = ggplot2::aes(color = group),  # standard aes() ok here
    ggplot2::aes(color = colss),
    size = 1.8,
    alpha = 1
  )

{
  ggtern::ggtern(
    data = for_ternary.b %>% filter(bootid == 1),
    mapping = ggtern::aes(x = cdf_lower, y = cdf_middle, z = cdf_upper)  # IMPORTANT: ggtern::aes()
  ) +
    # Points colored by group (color scale is ggplot2)
    ggplot2::geom_point(
      #mapping = ggplot2::aes(color = group),  # standard aes() ok here
      ggplot2::aes(color = as.factor(grouping)),
      size = 1.8,
      alpha = 1
    ) +
    ggplot2::scale_colour_viridis_d()
  # Ternary axis labels
  ggplot2::labs(
    T = "Middle CDF",
    L = "Lower CDF",
    R = "Upper CDF"
  ) +
    # Clean look (ggtern theme)
    ggtern::theme_rgbw() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
      plot.subtitle = ggplot2::element_text(hjust = 0.5),
      # ternary grid lines
      tern.panel.grid.major = ggplot2::element_line(linewidth = 0.25),
      tern.panel.grid.minor = ggplot2::element_line(linewidth = 0.12),
      
      # triangle border + ticks
      tern.axis.line  = ggplot2::element_line(linewidth = 0.30),
      tern.axis.ticks = ggplot2::element_line(linewidth = 0.25),
      legend.box = "vertical"
    ) 
  }

index_in_clust <- for_ternary.b %>% 
  group_by(index, grouping) %>%
  summarize(nn = n()) %>%
  ungroup() %>%
  group_by(index) %>%
  mutate(prop_n = nn / 6) %>%
  filter(prop_n == max(prop_n))

predout %>% filter(bootid == 6) %>%
  dplyr::select(index, lon, lat) %>%
  left_join(., index_in_clust %>% dplyr::select(index, grouping, prop_n)) %>% { 
                ggplot(., ggplot2::aes(lon, lat)) + 
                  geom_tile(ggplot2::aes(fill = as.factor(grouping), alpha = prop_n)) + 
                  scale_fill_viridis_d()}


