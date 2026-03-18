### I think we'll want something like a few points on the map in the different clusters that we pull 
 ### out and show a distribution of serology values. (Probably something like a spaghetti plot of the 
 ### bootstrapped PDFs, overlain with a histogram/rug/dotplot of measured serology values within a radius 
 ### of that point, and maybe with a transformed x-axis to make it easier to see the difference between
 ### things.).The overlay with data points on the map will be useful, too.

out_of_data_est_wrapper_adj <- function(preds, predict_data, fitting_scale, outpath, overwrite) {
  
  model_fits <- preds$fitted_models[[1]]
  
    ## First build the predictions
    prepared_predictions <- purrr::map(1:nrow(model_fits), .f = function(i) {
      tfit        <- list(model_fits[i, ])
      names(tfit) <- preds$bootid
      tp          <- predict_model(fitted_model_tib = tfit, predict_data = predict_data$chunk[[1]])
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

tar_load(prepared_predictions_map); tar_load(Africa_covariate_set); tar_load(africa_regions)
tar_load(partially_cleaned_data); tar_load(prepared_predictions_evaluation)
tar_load(model_data_updated); tar_load(fitted_models_for_prediction_by_bootid)
tar_load(best_cdf_param_set)
tar_load(fitting_scale)

## Run code in plotting_map_scr.R through to result

result %>% filter(lon > 38.3, lon < 38.6, lat > -0.2, lat < 0.2)
cind <- 232706

result %>% filter(lon > 36.8, lon < 37.2, lat > -0.2, lat < 0.2)
cind <- 226841

prepared_predictions_map %>% filter(index == cind) 

preds_with_fits_boot_adj <- tibble(bootid = names(fitted_models_for_prediction_by_bootid), fitted_models = fitted_models_for_prediction_by_bootid) %>%
  mutate(bootid = as.numeric(bootid)) %>% 
  left_join(., best_cdf_param_set %>% nest(cdf_params = -bootid))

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

tf.f.f <- tf.f %>% dplyr::select(cdfs) %>% mutate(bootid = seq(n())) %>% unnest(cols = cdfs) 
tf.f.f %>% { ggplot(., aes(Prediction, cdf)) + geom_line(aes(group = bootid)) }
tf.f.f %>% { ggplot(., aes(Prediction, pdf)) + geom_line(aes(group = bootid)) }

tf.f.f %<>% group_by(bootid) %>% mutate(po = seq(n())) %>%
  mutate(pdf = ifelse(po == 1, pdf[po == 1] + pdf[po == 2], pdf)) %>%
  filter(po != 2) %>% ungroup()

tf.f.f %>% filter(po != 1) %>% { ggplot(., aes(Prediction, pdf)) + geom_line(aes(group = bootid)) }

tf.f.f %>% mutate(Prediction = round(Prediction, 2)) %>% 
  group_by(Prediction, bootid) %>%
  summarize(pdf = sum(pdf)) %>% {
    ggplot(., aes(Prediction, pdf)) + geom_line(aes(group = bootid))
  }

cdf_to_pdf <- function(cdf_tbl, spar = 0.5) {
  cdf_tbl <- cdf_tbl %>% arrange(x)
  
  # smooth.spline gives a smooth curve through the CDF
  fit <- smooth.spline(x = cdf_tbl$x, y = cdf_tbl$cdf, spar = spar)
  
  # predict derivative on the same grid
  deriv_vals <- predict(fit, x = cdf_tbl$x, deriv = 1)$y
  
  # enforce nonnegative density for presentation
  tibble(
    x = cdf_tbl$x,
    pdf = pmax(deriv_vals, 0)
  ) %>%
    mutate(pdf = pdf / sum(pdf * c(0, diff(x))))   # renormalize approximately
}

tf.pdf <- tf.f.f %>% rename(x = Prediction) %>%
  group_by(bootid) %>%
  group_modify(~ cdf_to_pdf(.x, spar = 0.45)) %>%
  ungroup() 

tf.pdf %>% { ggplot(., aes(x, pdf)) + geom_line(aes(group = bootid)) }

partially_cleaned_data$raw_data[[5]] %>% 
  filter(Country == "Kenya") %>%
  filter(Species != "Human") %>%
  filter(
    Latitude  > -2.25, Latitude < 2.25
    , Longitude > 37.75, Longitude < 40.25
  ) %>% arrange(Seroprevalence) %>% {
    ggplot(., aes(x = Seroprevalence)) + geom_histogram(fill = "firebrick3", colour = NA, alpha = 0.3) +
      theme_minimal()
  }

partially_cleaned_data$raw_data[[5]] %>% 
  filter(Country == "Kenya") %>%
  filter(Species != "Human") %>%
  filter(
    Latitude  > -2.25, Latitude < 2.25
    , Longitude > 36, Longitude < 38
  ) %>% arrange(Seroprevalence) %>% {
    ggplot(., aes(x = Seroprevalence)) + geom_histogram(fill = "firebrick3", colour = NA, alpha = 0.3) +
      theme_minimal()
  }

partially_cleaned_data$raw_data[[5]] %>% 
  filter(Country == "Mozambique") %>%
  filter(Species != "Human") %>%
 # filter(
#    (Latitude < -20 & Longitude > 32.2) |
#    (Longitude > 38.5)
#  ) %>%
  arrange(Seroprevalence) %>% {
    ggplot(., aes(x = Seroprevalence)) + geom_histogram(fill = "firebrick3", colour = NA, alpha = 0.3) +
      theme_minimal()
  }

partially_cleaned_data$raw_data[[5]] %>% 
  filter(Country == "Kenya") %>%
  filter(Species != "Human") %>%
  filter(
#    Latitude  > -2.25, Latitude < 2.25
#  , Longitude > 37.75, Longitude < 40.25
    Latitude  > -2.25, Latitude < 2.25
    , Longitude > 36, Longitude < 38
  ) %>% arrange(Seroprevalence) %>%
  mutate(emp_cdf = row_number() / n()) %>%
  dplyr::select(emp_cdf, Seroprevalence) %>% {
    ggplot(., aes(x = Seroprevalence, y = emp_cdf)) + geom_line(colour = "firebrick3") +
     # geom_line(data = tf.f.f, aes(Prediction, cdf, group = bootid), alpha = 0.5) +
    ylab("Empirical vs Predicted CDFs") 
  }

partially_cleaned_data$raw_data[[5]] %>% 
  filter(Country == "Kenya") %>%
  filter(Species != "Human") %>%
  filter(
    Latitude  > -2.25, Latitude < 2.25
  , Longitude > 36, Longitude < 38
  ) %>% arrange(Seroprevalence) %>%
  mutate(emp_cdf = row_number() / n()) %>%
  dplyr::select(emp_cdf, Seroprevalence) %>% {
    ggplot(., aes(x = Seroprevalence, y = emp_cdf)) + geom_line(colour = "firebrick3") +
      geom_line(data = tf.f.f, aes(Prediction, cdf, group = bootid), alpha = 0.5) +
      ylab("Empirical vs Predicted CDFs")
  }


df <- partially_cleaned_data$raw_data[[5]] %>% 
  filter(Country == "Kenya") %>%
  filter(Species != "Human") %>%
  filter(
#    Latitude  > -2.25, Latitude < 2.25
#  , Longitude > 36, Longitude < 38
    Latitude  > -2.25, Latitude < 2.25
  , Longitude > 37.75, Longitude < 40.25
  )


breaks <- seq(0, 1, by = 0.025)

model_hist_overlay <- tf.f.f %>%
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

ggplot(df, aes(x = Seroprevalence)) +
  geom_histogram(aes(y = after_stat(density)),
                 breaks = breaks,
                 fill = "firebrick3", color = "white", alpha = 0.3) +
  geom_step(data = model_hist_overlay,
            aes(x = x_left, y = pdf, group = bootid),
            color = "black", alpha = 0.5, linewidth = 0.8) +
  
  coord_cartesian(xlim = c(0, 1)) +
  labs(x = "Seroprevalence", y = "Density")

df %>% {
  ggplot(., aes(x = Seroprevalence)) + geom_density(colour = "firebrick3") +
    geom_line(data = tf.pdf, aes(x, pdf, group = bootid)) +
    geom_his
    }
