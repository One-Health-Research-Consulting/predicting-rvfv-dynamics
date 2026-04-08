############
### Making prediction maps for paper and presentation
############


##### Start by reading in some cluster maps produced on Sycorax and downloaded in a complete form ------------------
clusters_25_50_0.8_0.2_0.5_0.90_0.7 <- readRDS("outputs/clusters/clusters_25_50_0.8_0.2_0.5_0.90_0.7.Rds")
clusters_25_50_0.8_0.2_0.7_0.85_0.7 <- readRDS("outputs/clusters/clusters_25_50_0.8_0.2_0.7_0.85_0.7.Rds")
clusters_25_50_0.8_0.2_0.5_0.80_0.65 <- readRDS("outputs/clusters/clusters_25_50_0.8_0.2_0.5_0.80_0.65.Rds")
clusters_50_50_0.8_0.2_0.5_0.90_0.7 <- readRDS("outputs/clusters/clusters_50_50_0.8_0.2_0.5_0.90_0.7.Rds")
clusters_50_50_0.8_0.2_0.7_0.85_0.7 <- readRDS("outputs/clusters/clusters_50_50_0.8_0.2_0.7_0.85_0.7.Rds")

clusters_25_50_0.8_0.2_0.5_0.90_0.7$map.gg[[1]]
clusters_25_50_0.8_0.2_0.7_0.85_0.7$map.gg[[1]]
clusters_25_50_0.8_0.2_0.5_0.80_0.65$map.gg[[1]]
clusters_50_50_0.8_0.2_0.5_0.90_0.7$map.gg[[1]]
clusters_50_50_0.8_0.2_0.7_0.85_0.7$map.gg[[1]]

clusters_25_50_0.8_0.2_0.5_0.80_0.65$predictions[[1]] %>% 
  ungroup() %>%
  filter(grouping == "Epidemic - High") %>%
  filter(cert_level == 1)


##### Some country figures with estimated pdf curves against raw seroprevalence data made here + in the
##### file "temp_predict_clust.R" ------------------

out_of_data_est_wrapper_adj <- function(preds, predict_data, fitting_scale, outpath, overwrite) {
  
  model_fits <- preds$fitted_models[[1]]
  
  ## First build the predictions
  prepared_predictions <- purrr::map(1:nrow(model_fits), .f = function(i) {
    tfit        <- list(model_fits[i, ])
    names(tfit) <- preds$bootid
    tp          <- predict_model(fitted_model_tib = tfit, predict_data = predict_data$chunk[[1]])
    print(i)
    tp
  }) %>% bind_rows() 
  
  ## Next do the weighting of the quantiles based on species abundance
  prepared_predictions %<>% 
    group_by(index, Quantile) %>% 
    mutate(Prediction_S = weighted.mean(Prediction, Species_weight), .after = Prediction) %>%
    filter(Species == unique(Species)[1]) %>% 
    ungroup() %>%
    mutate(Species = "All", Species_weight = 1)
  
  ## Recording all quantiles
  all_quants    <- prepared_predictions %>% dplyr::select(Method, point_id, index, Quantile, Prediction) 
  
  quants_tibble <- tibble(all_quantiles = c(all_quants %>% pivot_wider(values_from = Prediction, names_from = Quantile) %>% list()))
  
  ## cdf_params for this boot
  cdfp <- preds$cdf_params[[1]]
  
  ## Then calculate the cdfs for all of these points
  map_cdfs   <- build_cdf_pdf(
    preds             = tibble(chunk = prepared_predictions %>% list())
    , fitting_scale     = fitting_scale
    , smooth_zeros      = cdfp$smooth_zeros
    , smoothness_adjust = cdfp$smoothness_adjust
    , sero_at_zero      = cdfp$sero_at_zero
    , second_sero       = cdfp$second_sero
    , start_k           = cdfp$start_k
    , uni_point_id_name = "index"
    , debugging         = FALSE)
  
  return(map_cdfs)
  
}

cind <- 232706
cind <- 226841
tar_load(Africa_covariate_set)
tar_load(model_data_updated)
tar_load(preds_with_fits_boot)
tar_load(partially_cleaned_data)

preds_with_fits_boot_adj <- preds_with_fits_boot_adj %>% filter(bootid < 50)

smallset <- Africa_covariate_set %>%
  # filter(lat <= -22, lon <= 40) %>%
  mutate(Species = factor(Species, levels = levels(model_data_updated$Species))) %>%
  mutate(N_as_pred = log(100), Outbreak_Numeric = NA) %>%
  mutate(y = NA, .after = index) %>%
  ## irrelevant because this is just an index column and it means nothing for out of sample predictions
  mutate(chunk_up = floor(index / 2500) + 1, raw_id = 1, .after = index) %>%
  filter(index == cind)

for (i in 1:nrow(preds_with_fits_boot_adj)) {
  
  print(i)
  
  tf <- out_of_data_est_wrapper_adj(
      preds              = preds_with_fits_boot_adj[i, ]
    , predict_data       = tibble(chunk = list(smallset))
    , fitting_scale      = fitting_scale
    , outpath            = "outputs/predictions"
    , overwrite          = FALSE)
  
  if (i == 1) {
    tf.f <- tf
  } else {
    tf.f <- rbind(tf.f, tf)
  }
  
  
}

tf.f.232706 <- tf.f
tf.f.226841 <- tf.f

tf.f.232706.s <- tf.f.232706 %>% dplyr::select(cdfs) %>% mutate(bootid = seq(n())) %>% unnest(cols = cdfs) 
tf.f.226841.s <- tf.f.226841 %>% dplyr::select(cdfs) %>% mutate(bootid = seq(n())) %>% unnest(cols = cdfs) 

breaks <- seq(0, 1, by = 0.025)

model_hist_overlay <- tf.f.226841.s %>%
  rename(x = Prediction) %>%
  group_by(bootid) %>%
  do({
    cdf_at_breaks <- approx(.$x, .$cdf, xout = breaks, rule = 2)$y
    tibble(
      model = unique(.$bootid)
      , x_left = breaks[-length(breaks)]
      , x_right = breaks[-1]
      , x_mid = (breaks[-length(breaks)] + breaks[-1]) / 2
      , pdf = diff(cdf_at_breaks) / diff(breaks)
    )
  }) %>%
  ungroup()

df <- partially_cleaned_data$raw_data[[5]] %>% 
  filter(Country == "Kenya") %>%
  filter(Species != "Human") %>%
  filter(
        Latitude  > -2.25, Latitude < 2.25
      , Longitude > 36, Longitude < 38
    #Latitude  > -2.25, Latitude < 2.25
    #, Longitude > 37.75, Longitude < 40.25
  )

ggplot(df, aes(x = Seroprevalence)) +
  geom_histogram(aes(y = after_stat(density)),
                 breaks = breaks,
                 fill = "firebrick3", color = "white", alpha = 0.3) +
  geom_step(data = model_hist_overlay,
            aes(x = x_left, y = pdf, group = bootid),
            color = "black", alpha = 0.2, linewidth = 0.8) +
  coord_cartesian(xlim = c(0, 1)) +
  labs(x = "Seroprevalence", y = "Density")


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
    ) +
    geom_point(data = data.frame(lat = 0, lon = 37), colour = "black", size = 3) +
    geom_rect(
      ymin = 0 - 2,
      ymax = 0 + 2,
      xmin = 36.8 - 1,
      xmax = 36.8 + 1,
      fill = NA,
      color = "black",
      linewidth = 1
    )
}

result %>% filter(country == "GAB") %>% { 
  ggplot(., aes(lon, lat)) + 
    geom_tile(aes(fill = cat_unc), colour = NA) + 
    scale_fill_manual(values = pal_vec, name = "Category × uncertainty") +
    theme_minimal() +
    theme(legend.position = "none") +
    geom_point(data = data.frame(lat = -2, lon = 10), colour = "black", size = 3) +
    geom_rect(
      ymin = -2 - 2,
      ymax = -2 + 2,
      xmin = 10 - 1,
      xmax = 10 + 2,
      fill = NA,
      color = "black",
      linewidth = 1
    ) 
}
