#' Build the probability inegral transform histograms for internal model validation
#'
#'
#' @title pit_outcomes

#' @param dat model_data_updated %>% filter(data_type == "test") 
#' @param preds built_cdf_pdf
#' @return Tibble of search grid and other needs for model tuning
#' @author Morgan Kain
#' @export

generate_pit_metric <- function(dat, preds, all_dat) {
  
  bootid <- names(preds)
  
  preds <- preds[[1]] %>% 
    dplyr::select(cdfs) %>% 
    unnest(cdfs)
  
  raw_ids <- apply(
    preds$raw_id_new %>% matrix()
  , 1
  , FUN = function(x) strsplit(x, "-")[[1]][1]
  ) %>% as.numeric()
  
  ## Extract cdfs in the test set
  preds %<>% mutate(raw_id_check = raw_ids, .after = raw_id_new)
  
  needed_ids  <- unique(dat$raw_id)
  
  missids     <- unique(preds$raw_id_check)[which(unique(preds$raw_id_check) %notin% needed_ids)]
  if (length(missids) > 0) {
    point_ids <- unique(preds$raw_id_check)[-(which(unique(preds$raw_id_check) %notin% needed_ids))]
  } else {
    point_ids <- succ_ids
  }
  
  ## Build the required data structures
   ## y_grid is just the grid over seroprevalence for which the cdf is calculated
  y_grid <- preds %>% filter(raw_id_new == unique(raw_id_new)[1]) %>% pull(Prediction) 
  
  preds %<>% filter(raw_id_check %in% point_ids)
  
  ## First step to build a matrix of cdf estimates for all of the test points
  Fhat <- preds %>% 
    arrange(raw_id_check, raw_id_new, Prediction) %>%
    dplyr::select(raw_id_check, raw_id_new, Prediction, cdf)
  
  ## Mapping of the two point ids
  needed_raw_y <- Fhat %>%
    group_by(raw_id_new) %>% 
    dplyr::slice(1) %>%
    arrange(raw_id_check) %>% 
    pull(raw_id_check)
  
  Fhat %<>% pivot_wider(names_from = Prediction, values_from = cdf) 
  
  ## True values
  y_obs  <- dat %>%
    arrange(raw_id) %>%
    filter(raw_id %in% needed_raw_y) %>% 
    dplyr::select(raw_id, y)
  
  if (any(Fhat$raw_id_check != y_obs$raw_id)) {
    stop("ids are not lining up, needs some debugging")
  }
    
  y_obs <- y_obs$y
  
  Fhat %<>% dplyr::select(-c(raw_id_new, raw_id_check)) %>% as.matrix()
  
  ## PIT for estimated CDF
   ## Some repeat tests given that there is some randomization (via uniform draws) in the pit
  u <- purrr::map(1:20, .f = function(i) {
    
  u <- randomized_pit_grid(Fhat, y_grid, y_obs)
  tibble(u)
  
  }) %>% bind_cols() %>% rowMeans()

  df_test <- dat %>% 
    mutate(pit = u, .after = raw_id) %>%
    dplyr::select(pit, y, lon, lat, block_id, evapotrans_mean) %>%
    group_by(lon, lat) %>%
    summarize(pit = mean(pit), block_id = mean(block_id), y = mean(y)) %>%
    ungroup() %>%
    mutate(point_id = seq(n()))
  
  sf_pts <- st_as_sf(df_test, coords = c("lon", "lat"), crs = 4326)
  sf_pts <- st_transform(sf_pts, 3857)  # project for distance-based neighbors
  
  sf_for_map <- st_as_sf(all_dat %>% dplyr::select(point_id, lon, lat, evapotrans_mean), coords = c("lon", "lat"), crs = 4326)
  sf_for_map <- st_transform(sf_for_map, 3857)  # project for distance-based neighbors
  
  pit_map <- sf_for_map %>% 
    left_join(all_dat %>% dplyr::select(lon, lat, point_id)) %>% {
    ggplot(., aes(lon, lat, fill = evapotrans_mean)) + 
      geom_tile() +
      scale_fill_gradient2(name = "Evapotrans", breaks = seq(1, 100, by = 5)
                           , low = "white", mid = "grey90", high = "grey80") +
      geom_point(
        data = sf_pts %>% left_join(df_test %>% dplyr::select(-pit, -block_id, -y)) %>% mutate(evapotrans_mean = 1)
      , aes(x = lon, y = lat, colour = pit), size = 1) +
      coord_fixed() +
      theme_minimal() 
  }
  
  coords <- st_coordinates(sf_pts)
  knn    <- knearneigh(coords, k = 6)   
  nb     <- knn2nb(knn)
  lw     <- nb2listw(nb, style = "W")
  
  z <- df_test$pit - 0.5
  
  moran_z <- moran.test(z, lw, randomisation = TRUE)
  
  under       <- as.integer(df_test$pit > 0.8)
  moran_under <- moran.test(under, lw, randomisation = TRUE)
  
  over       <- as.integer(df_test$pit < 0.2)
  moran_over <- moran.test(over, lw, randomisation = TRUE)
  
  return(
    tibble(
      bootid      = bootid
    , PIT         = u %>% list()
    , diagnostics = tibble(
        overall_moran = moran_z$estimate[1]
      , moran_under   = moran_under$estimate[1]
      , moran_over    = moran_over$estimate[1]
    ) %>% list()
    , map         = pit_map %>% list()
  ) 
  )

}

  
## Series of helper functions -----------------------------------------------------

rand_pit_grid <- function(F_row, y_grid, y) {
  # clamp y into grid range
  y <- max(min(y, y_grid[length(y_grid)]), y_grid[1])
  
  # find upper grid index hi such that y_grid[hi] >= y
  hi <- findInterval(y, y_grid) + 1L
  hi <- min(max(hi, 1L), length(y_grid))
  lo <- max(hi - 1L, 1L)
  
  Flo <- F_row[lo]
  Fhi <- F_row[hi]
  
  # numerical safety
  a <- min(Flo, Fhi)
  b <- max(Flo, Fhi)
  
  runif(1, a, b)
}

randomized_pit_grid <- function(Fhat, y_grid, y_obs) {
  vapply(seq_len(nrow(Fhat)), function(i) {
    rand_pit_grid(Fhat[i, ], y_grid, y_obs[i])
  }, numeric(1))
}
  
## returns F(y) with linear interpolation; grid is very fine, so probably would get just about
 ## an identical answer to just round the probability to the nearest 0.001
cdf_at <- function(F_row, y_grid, y) {
 approx(x = y_grid, y = F_row, xout = y, method = "linear", ties = "ordered", rule = 2)$y
}

## Return the smallest y such that F(y) >= tau
q_at <- function(F_row, y_grid, tau) {

  idx <- which(F_row >= tau)[1]
  
  ## Safety but basically not needed
  if (is.na(idx)) return(max(y_grid)) 
  if (idx == 1) return(y_grid[1])
  
  ## linear interpolate between idx-1 and idx. Again, very fine grid so subtration about similar
   ## but better to be thorough 
  y1 <- y_grid[idx - 1]; y2 <- y_grid[idx]
  f1 <- F_row[idx - 1] ;  f2 <- F_row[idx]
  
  if (f2 == f1) return(y2)
  
  return(y1 + (tau - f1) * (y2 - y1) / (f2 - f1))
  
}

## Calculate the PIT, doing a bit of "smudging" at 0 due to collapsing of density at 0 / 0.001 given
 ## how the CDF is generated for the discrete grid
randomized_pit       <- function(Fhat, y_grid, y_obs, eps0 = 0) {
  
  n <- length(y_obs)
  u <- numeric(n)
  
  F0  <- Fhat[, 1]          
  F0m <- rep(eps0, n)     
  
  ## Get the CDF value at each y, doing the runif at 0 for the "smudging" at the border in
   ## probability space [0, ]
  for (i in seq_len(n)) {
    yi <- y_obs[i]
    if (yi <= 0) {
      u[i] <- runif(1, min = F0m[i], max = F0[i])
    } else {
      u[i] <- cdf_at(Fhat[i, ], y_grid, yi)
    }
  }
  
  return(u)
  
}

## If injecting binomial sampling error based on N into the PIT calculation (i.e., to simulate
 ## the process of doing sampling in an area), need to draw values from the cdf
 ## this function does that -- gets the "empirical" CDF with binomial sampling injected noise into the predicted
 ## cdf which we are treating here (if we go this direction) as the "latent" cdf
draw_from_cdf <- function(Frow, grid, M) {
  approx(x = Frow, y = grid, xout = runif(M), rule = 2, ties = "ordered")$y
}

## PIT with the binomial error injected draws 
rand_pit      <- function(draws, y) {
  F_left <- mean(draws <  y)
  F_at   <- mean(draws <= y)
  runif(1, F_left, F_at)
}

