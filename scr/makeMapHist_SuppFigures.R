#####
## Build the somewhat complicated Map + Histogram supplemental figures
#####

###### Functions ----------------------------------------------------------------------------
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
out_of_data_est_wrapper_adj_parallel <- function(k, preds, predict_data, fitting_scale, outpath, overwrite) {
  
  preds <- preds[k, ]
  
  model_fits <- preds$fitted_models[[1]]
  
  ## First build the predictions
  prepared_predictions <- try({
    purrr::map(1:nrow(model_fits), .f = function(i) {
      tfit        <- list(model_fits[i, ])
      names(tfit) <- preds$bootid
      tp          <- predict_model(fitted_model_tib = tfit, predict_data = predict_data$chunk[[1]])
      print(i)
      tp
    }) %>% bind_rows() 
  }, silent = TRUE)
  
  if (class(prepared_predictions)[1] == "try-error") {
    return(NULL)
  } 
  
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
  map_cdfs   <- try({
    build_cdf_pdf(
      preds             = tibble(chunk = prepared_predictions %>% list())
      , fitting_scale     = fitting_scale
      , smooth_zeros      = cdfp$smooth_zeros
      , smoothness_adjust = cdfp$smoothness_adjust
      , sero_at_zero      = cdfp$sero_at_zero
      , second_sero       = cdfp$second_sero
      , start_k           = cdfp$start_k
      , uni_point_id_name = "index"
      , debugging         = FALSE)
  }, silent = TRUE)
  
  if(class(map_cdfs)[1] == "try-error") {
    return(NULL)
  }
  
  return(map_cdfs)
  
}
getCDFS                     <- function(mapdat, modfits, centerpoints, focal_country, fulldat, moddata) {
  
  thiscind    <- centerpoints %>% filter(Country == focal_country) %>% pull(center)
  centerpoint <- mapdat %>% filter(index == thiscind)
  
  smallset <- fulldat %>%
    mutate(Species = factor(Species, levels = levels(moddata$Species))) %>%
    mutate(N_as_pred = log(100), Outbreak_Numeric = NA) %>%
    mutate(y = NA, .after = index) %>%
    ## irrelevant because this is just an index column and it means nothing for out of sample predictions
    mutate(chunk_up = floor(index / 2500) + 1, raw_id = 1, .after = index) %>%
    filter(index == centerpoint$index)
  
  allcdfs <- purrr::map(1:nrow(modfits), .f = function(i) {
    
    tf <- try({
      out_of_data_est_wrapper_adj(
        preds              = modfits[i, ]
        , predict_data       = tibble(chunk = list(smallset))
        , fitting_scale      = fitting_scale
        , outpath            = "outputs/predictions"
        , overwrite          = FALSE)
    }, silent = T)
    
    if (class(tf)[1] != "try-error") {
      return(tf)
    } else {
      return(NULL)
    }
    
  })
  
  allcdfs %<>% bind_rows() %>% dplyr::select(cdfs) %>% mutate(bootid = seq(n())) %>% unnest(cols = cdfs) 
  
  return(allcdfs)
  
}
getCDFS_parallel            <- function(mapdat, modfits, centerpoints, focal_country, fulldat, moddata) {
  
  thiscind    <- centerpoints %>% filter(Country == focal_country) %>% pull(center)
  centerpoint <- mapdat %>% filter(index == thiscind)
  
  smallset <- fulldat %>%
    mutate(Species = factor(Species, levels = levels(moddata$Species))) %>%
    mutate(N_as_pred = log(100), Outbreak_Numeric = NA) %>%
    mutate(y = NA, .after = index) %>%
    ## irrelevant because this is just an index column and it means nothing for out of sample predictions
    mutate(chunk_up = floor(index / 2500) + 1, raw_id = 1, .after = index) %>%
    filter(index == centerpoint$index)
  
  allcdfs <- mclapply(
    X                  = seq_len(nrow(modfits))
    , FUN                = out_of_data_est_wrapper_adj_parallel
    , preds              = modfits
    , predict_data       = tibble(chunk = list(smallset))
    , fitting_scale      = fitting_scale
    , outpath            = "outputs/predictions"
    , overwrite          = FALSE
    , mc.cores           = 15
  )
  
  allcdfs %<>% bind_rows() %>% dplyr::select(cdfs) %>% mutate(bootid = seq(n())) %>% unnest(cols = cdfs) 
  
  return(allcdfs)
  
}
makeMapHist_SuppFigures     <- function(mapdat, modfits, allcdfs, centerpoints, focal_country, lonwidth, latwidth, fulldat, moddata, rawdat) {
  
  thiscind    <- centerpoints %>% filter(Country == focal_country) %>% pull(center)
  centerpoint <- mapdat %>% filter(index == thiscind)
  longcountry <- centerpoints %>% filter(Country == focal_country) %>% pull(Country_long)
  
  ## Step 1 is to get the center point of interest for a given country
  gg.map <- result %>% filter(country == focal_country) %>% {
    ggplot(., aes(lon, lat)) + 
      geom_tile(aes(fill = cat_unc), colour = NA) +
      scale_fill_manual(values = pal_vec, name = "Category × uncertainty") +
      theme_minimal() +
      theme(legend.position = "none") + 
      geom_point(data = centerpoint, size = 2) +
      geom_rect(
        xmin = centerpoint$lon - lonwidth
        , xmax = centerpoint$lon + lonwidth
        , ymin = centerpoint$lat - latwidth
        , ymax = centerpoint$lat + latwidth
        , fill = NA, color = "black", linewidth = 1) 
  }
  
  smallset <- fulldat %>%
    mutate(Species = factor(Species, levels = levels(moddata$Species))) %>%
    mutate(N_as_pred = log(100), Outbreak_Numeric = NA) %>%
    mutate(y = NA, .after = index) %>%
    ## irrelevant because this is just an index column and it means nothing for out of sample predictions
    mutate(chunk_up = floor(index / 2500) + 1, raw_id = 1, .after = index) %>%
    filter(index == centerpoint$index)
  
  ## Step 2 is to build the stepwise PDFs from the prior built CDFs
  breaks <- seq(0, 1, by = 0.025)
  
  model_hist_overlay <- allcdfs %>%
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
  
  ## Step 4 is to get the empirical data
  df <- rawdat %>% 
    filter(Country == longcountry) %>%
    filter(Species != "Human") %>%
    filter(
      Longitude > centerpoint$lon - lonwidth
      , Longitude < centerpoint$lon + lonwidth
      , Latitude > centerpoint$lat - latwidth
      , Latitude < centerpoint$lat + latwidth
    )
  
  gg.hist <- ggplot(df, aes(x = Seroprevalence)) +
    geom_histogram(aes(y = after_stat(density)),
                   breaks = breaks,
                   fill = "firebrick3", color = "white", alpha = 0.3) +
    geom_step(data = model_hist_overlay,
              aes(x = x_left, y = pdf, group = bootid),
              color = "black", alpha = 0.1, linewidth = 0.8) +
    coord_cartesian(xlim = c(0, 1)) +
    labs(x = "Seroprevalence", y = "Density")
  
  return(
    tibble(
      ggmap  = gg.map %>% list()
      , gghist = gg.hist %>% list()
    )
  )
  
}


###### Load stuff ----------------------------------------------------------------------------
predclust      <- readRDS("outputs/saved_from_sycorax/clusters_25_50_0.8_0.2_0.5_0.80_0.65.Rds")
adj_pred_clust <- predclust$predictions[[1]]
tar_load(Africa_covariate_set)
tar_load(africa_regions)
tar_load(model_data_updated)
tar_load(preds_with_fits_boot_adj)
tar_load(partially_cleaned_data)
tar_load(fitting_scale)

library(parallel)


###### Pre-function prep to build needed objects --------------------------------------------

## Add country labels to predictions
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

## Build palette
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

## Set up center points for countries
country_centerpoints <- tibble(
  Country      = c("KEN", "GAB", "ZAF", "MOZ", "TUN")
  , Country_long = c("Kenya", "Gabon", "South Africa", "Mozambique", "Tunisia")
  , center       = c(232706, 74165, 142986, 211626, 70314)
)


###### Function calls ----------------------------------------------------------------------------

focalcount <- "MOZ"

focalCDFS <- getCDFS_parallel(
  mapdat        = result
  , modfits       = preds_with_fits_boot_adj
  , centerpoints  = country_centerpoints
  , focal_country = focalcount
  , fulldat       = Africa_covariate_set
  , moddata       = model_data_updated
)

focalCDFS.MOZ <- focalCDFS

saveRDS(focalCDFS.MOZ, "outputs/figures/focalCDFS.MOZ.Rds")

focalcount <- "TUN"

focalCDFS <- getCDFS_parallel(
  mapdat        = result
  , modfits       = preds_with_fits_boot_adj
  , centerpoints  = country_centerpoints
  , focal_country = focalcount
  , fulldat       = Africa_covariate_set
  , moddata       = model_data_updated
)

focalCDFS.TUN <- focalCDFS

saveRDS(focalCDFS.TUN, "outputs/figures/focalCDFS.TUN.Rds")






suppplot <- makeMapHist_SuppFigures(
  mapdat        = result
  , modfits       = preds_with_fits_boot_adj
  , allcdfs       = focalCDFS
  , centerpoints  = country_centerpoints
  , focal_country = focalcount
  , lonwidth      = 3
  , latwidth      = 3
  , fulldat       = Africa_covariate_set
  , moddata       = model_data_updated
  , rawdat        = partially_cleaned_data$raw_data[[6]]
)

## Look at them
suppplot$ggmap[[1]]  
suppplot$gghist[[1]] + theme_minimal()


suppplot.GAB <- suppplot
suppplot.GAB$ggmap[[1]]
suppplot.ZAF <- suppplot
suppplot.MOZ <- suppplot
suppplot.TUN <- suppplot

