finalized_data$cleaned_data[[5]] %>% 
  mutate(
    Outbreak_Numeric = plyr::mapvalues(
      Outbreak_Numeric
      , from = c("Between", "Near")
      , to   = c("Inter-epidemic", "In year or year after")
    )
  ) %>% {
  ggplot(., aes(x = y)) + 
    geom_histogram(aes(fill = Outbreak_Numeric, y = after_stat(density))
                   , binwidth = 0.025, colour = NA, alpha = 0.5, position = "identity") +
    geom_density(aes(colour = Outbreak_Numeric), fill = NA) +
    scale_fill_brewer(palette = 'Dark2') +
    scale_colour_brewer(palette = 'Dark2') +
    xlab("Seroprevalence") +
    ylab("Density")
}

finalized_data$cleaned_data[[5]] %>% 
  mutate(
    Outbreak_Numeric = plyr::mapvalues(
      Outbreak_Numeric
    , from = c("Between", "Near")
    , to   = c("Inter-epidemic", "In year or year after")
    )
) %>% {
  
  ggplot(., aes(x = Outbreak_Numeric, y = y)) + 
    geom_violin(fill = "dodgerblue3", colour = NA, alpha = 0.2) +
    xlab("Sampling relative to Outbreak") +
    ylab("Seroprevalence")
  
}

## grab from scr_exploring_cutoffs.R
 ## and
## build_app_components.R
pdfs_with_group <- pixel_hist %>% 
  left_join(
    .
  , predicted_clusters$raw_preds_with_uncer[[1]] %>%
    group_by(grouping)
  ) %>% 
  filter(!is.na(grouping))

pdfs_with_group %>% 
  mutate(bin = round(bin, 4)) %>%
  filter(grouping == "Epidemic-Low") %>%
  filter(bin %in% c(0.0125, 0.8375)) %>%
  arrange(desc(val)) %>%
  group_by(index) %>%
  filter(val > 0.05) %>%
  filter(bin == 0.8375)

pdfs_with_group %>% 
  mutate(bin = round(bin, 4)) %>%
  filter(grouping == "Endemic-Strong") %>%
  filter(bin == 0.3125) %>% 
  arrange(desc(val))

examp_indices <- c(1193, 74508, 250232, 250248)

pdfs_with_group %>% filter(index %in% examp_indices) %>% {
  ggplot(., aes(x = bin, y = val)) +
    geom_line(aes(colour = grouping, group = interaction(index, grouping)), alpha = 1) +
    scale_color_manual(values = c("#A82E2E", "#C77979", "#85C1D8", "#2266A0", "#DCDCDC")) +
    guides(color = guide_legend(override.aes = list(alpha = 1))) +
    xlab("Seroprevalence") +
    ylab("Density") +
    facet_wrap(~grouping) +
    theme(
      strip.text.x = element_text(size = 8)
    , axis.text.x = element_text(size = 8)
    , axis.text.y = element_text(size = 8))
}

write.csv(
  pdfs_with_group %>% 
    filter(index %in% examp_indices) %>% 
    dplyr::select(index, bin, val, grouping) %>%
    mutate(grouping = plyr::mapvalues(
      grouping
    , from = c("Endemic", "Endemic-Strong")
    , to   = c("Endemic-Low", "Endemic-High")
    ))
  , "outputs/example_pdfs.csv"
)

pdfs_with_group %>% {
  ggplot(., aes(x = bin, y = val)) +
    geom_line(aes(colour = grouping, group = interaction(index, grouping)), alpha = 0.1) +
    scale_color_manual(values = c("#A82E2E", "#C77979", "#85C1D8", "#2266A0", "#DCDCDC")) +
    guides(color = guide_legend(override.aes = list(alpha = 1))) +
    xlab("Seroprevalence") +
    ylab("Density")
}

pdfs_with_group %>% filter(bin < 0.1) %>% {
  ggplot(., aes(x = bin, y = val)) +
    geom_line(aes(colour = grouping, group = interaction(index, grouping)), alpha = 0.2) +
    scale_color_brewer(palette = "Dark2") +
    guides(color = guide_legend(override.aes = list(alpha = 1))) +
    xlab("Seroprevalence") +
    ylab("Density")
}


### Scr opts for presentation

full_CDF_array %>% 
  mutate(Prediction = round(Prediction, 2)) %>%
  group_by(index) %>% 
  filter(Prediction == 0.71) %>% 
  arrange(`0`)


full_CDF_array %>% 
  filter(index == 102748) %>% {
    ggplot(., aes(Prediction, `0`)) + geom_point()
  }


i = 0
check_indices <- ttt %>% mutate(bin = round(bin, 4)) %>% 
  filter(bin == 0.4125) %>% arrange(desc(val)) %>%
  dplyr::slice(3000:3050) %>%
  pull(index)

i = i + 1

ttt %>% 
  filter(index == check_indices[i]) %>%
  {ggplot(., aes(x = bin, y = val)) + geom_line() + 
      xlab("Seroprevalence") + ylab("Density")}



