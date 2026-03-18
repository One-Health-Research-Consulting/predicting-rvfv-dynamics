## To make ternary plots:
 ## 1) Start here, once for_ternary is made
 ## 2) shift to working_on_ternary_plot.R and grouping_misc_work.R

tar_load(Africa_covariate_set)
tar_load(built_cdf_pdf)
tar_load(prepared_predictions_map)

emp_cdfs <- built_cdf_pdf %>% 
  dplyr::select(bootid, cdfs) %>% 
  unnest(cdfs)

raw_ids <- apply(
  emp_cdfs$raw_id_new %>% matrix()
  , 1
  , FUN = function(x) strsplit(x, "-")[[1]][1]
) %>% as.numeric()

emp_cdfs %<>% mutate(point_id = raw_ids, .after = raw_id_new)

emp_cdfs %>% filter(point_id == 800) %>% {
  ggplot(., aes(Prediction, cdf)) + geom_line(aes(colour = raw_id_new)) + 
    scale_colour_brewer(palette = 'Dark2')
}
 
smallset <- Africa_covariate_set %>% 
  group_by(index) %>% 
  dplyr::slice(1) %>% ungroup() %>%
  filter(index %in% unique(prepared_predictions_map$index)) %>%
  dplyr::select(index, lon, lat)

predout <- prepared_predictions_map %>% 
  dplyr::select(bootid, index, sero_x) %>%
  unnest(sero_x) %>% left_join(
    .
  , prepared_predictions_map %>% 
    dplyr::select(bootid, index, cdf_x) %>%
    unnest(cdf_x)
  ) %>% left_join(smallset)

## Try some clustering
for_ternary <- predout %>% mutate(
  cdf_middle  = cdf_50  - cdf_10
  , cdf_upper   = 1 - cdf_50
) %>% rename(cdf_lower = cdf_10) %>% dplyr::select(
  bootid, index, cdf_lower, cdf_middle, cdf_upper
)

for_ternary.b <- for_ternary %>% 
  pivot_longer(-c(bootid, index)) %>% 
  group_by(name, bootid) %>%
  arrange(value) %>%
  mutate(rank_order = seq(n())) %>%
  mutate(rank_order = rank_order / max(rank_order)) %>%
  dplyr::select(-value) %>%
  ungroup() %>%
  pivot_wider(names_from = name, values_from = rank_order)

#predout %>% mutate(sero_middle = sero_80 - sero_50) %>% { ggplot(., aes(cdf_1, sero_80)) + geom_point() + facet_wrap(~bootid)}
#predout %>% mutate(sero_middle = sero_80 - sero_50) %>% { ggplot(., aes(cdf_1, sero_middle)) + geom_point() + facet_wrap(~bootid)}
{
predout %>% mutate(
  sero_middle = sero_80 - sero_25
, cdf_middle  = cdf_25  - cdf_1
, cdf_upper   = cdf_50  - cdf_25
, cdf_top     = 1 - cdf_50
) %>% { ggplot(., aes(lon, lat)) + 
    geom_tile(aes(fill = cdf_10)) + 
    scale_fill_viridis_b(
      breaks = seq(0.05, 0.30, by = 0.025)
      ) +
    facet_wrap(~bootid)}

predout %>% mutate(
    cdf_middle  = cdf_50  - cdf_10
  , cdf_top     = 1 - cdf_50
) %>% { ggplot(., aes(lon, lat)) + 
    geom_tile(aes(fill = cdf_top)) + 
    scale_fill_viridis_b(
      breaks = seq(0.05, 0.25, by = 0.025)
    ) +
    facet_wrap(~bootid)}
}

## CDF

prepared_predictions_map %>% filter(bootid == 1) %>%
  dplyr::select(index, cdf_x) %>% 
  unnest(cdf_x) %>% 
  dplyr::select(index, cdf_1, cdf_95, cdf_50, cdf_80) %>%
  mutate(cdf_upper = cdf_95 - cdf_80) %>% 
  left_join(smallset) %>% {
    ggplot(., aes(cdf_1, cdf_upper)) + geom_point()
  }

prepared_predictions_map %>% filter(bootid == 1) %>%
  dplyr::select(index, cdf_x) %>% 
  unnest(cdf_x) %>% 
  dplyr::select(index, cdf_1, cdf_95, cdf_50) %>%
  mutate(cdf_upper = cdf_95 - cdf_50) %>% 
  left_join(smallset) %>% {
    ggplot(., aes(lon, lat)) + geom_tile(aes(fill = cdf_1)) +
      scale_fill_viridis_b()
  }

prepared_predictions_map %>% filter(bootid == 1) %>%
  dplyr::select(index, cdf_x) %>% 
  unnest(cdf_x) %>% 
  dplyr::select(index, cdf_1, cdf_95, cdf_50) %>%
  mutate(cdf_upper = cdf_95 - cdf_50) %>% 
  left_join(smallset) %>% {
    ggplot(., aes(lon, lat)) + geom_tile(aes(fill = cdf_upper)) +
      scale_fill_viridis_b(breaks = seq(0, 0.15, by = 0.025))
  }


## Sero

prepared_predictions_map %>% filter(bootid == 1) %>%
  dplyr::select(index, sero_x) %>% 
  unnest(sero_x) %>% 
  dplyr::select(index, sero_25, sero_95, sero_80) %>%
  mutate(sero_upper = sero_95 - sero_80, sero_mid = sero_80 - sero_25) %>% 
  left_join(smallset) %>% {
    ggplot(., aes(sero_25, sero_upper)) + geom_point()
  }

prepared_predictions_map %>% filter(bootid == 2) %>%
  dplyr::select(index, sero_x) %>% 
  unnest(sero_x) %>% 
  dplyr::select(index, sero_25, sero_95, sero_80) %>%
  mutate(sero_upper = sero_95 - sero_80, sero_mid = sero_80 - sero_25) %>% 
  left_join(smallset) %>% {
    ggplot(., aes(sero_mid, sero_upper)) + geom_point()
  }

prepared_predictions_map %>% filter(bootid == 2) %>%
  dplyr::select(index, sero_x) %>% 
  unnest(sero_x) %>% 
  dplyr::select(index, sero_25, sero_95, sero_80) %>%
  mutate(sero_upper = sero_95 - sero_80, sero_mid = sero_80 - sero_25) %>% 
  dplyr::select(sero_25, sero_mid, sero_upper) %>% pairs()

prepared_predictions_map %>% filter(bootid == 3) %>%
  dplyr::select(index, sero_x) %>% 
  unnest(sero_x) %>% 
  dplyr::select(index, sero_25, sero_95, sero_80) %>%
  mutate(sero_upper = sero_95 - sero_80, sero_mid = sero_80 - sero_25) %>% 
  left_join(smallset) %>% {
    ggplot(., aes(lon, lat)) + 
      geom_tile(aes(fill = sero_mid)) +
      scale_fill_viridis_b()
  }

prepared_predictions_map %>% filter(bootid == 3) %>%
  dplyr::select(index, sero_x) %>% 
  unnest(sero_x) %>% 
  dplyr::select(index, sero_25, sero_95, sero_80) %>%
  mutate(sero_upper = sero_95 - sero_80) %>% 
  left_join(smallset) %>% {
    ggplot(., aes(lon, lat)) + geom_tile(aes(fill = sero_upper)) +
      scale_fill_viridis_b()
  }

