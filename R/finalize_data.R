#' Finalize Data. Summarize spatial data and combine with seroprevalence data
#'
#'
#' @title finalize_data

#' @param all_dat nested tibble of semi-cleaned data
#' @param spat_dat spatial covariate data
#' @param spatial_distance radius in km for summarizing spatial data 
#' @param covs_to_keep parameters to use in model fitting
#'
#' @return nested tibble of cleaned data
#' @author Morgan Kain
#' @export

finalize_data <- function(all_dat, spat_dat, spatial_distance, covs_to_keep) {
  
  ## Load csv of covariates to use
  covs_to_keep <- read.csv(covs_to_keep) %>% pull(covs_to_keep)
  
  sero_dat <- all_dat[all_dat$dataset == "seroprevalence_data",]$cleaned_data[[1]]
  
  sero_dat %<>%
    rowwise() %>%
    mutate(
      active_location = {
        loc_vals <- pick(ends_with("_Location"))
        hits <- which(unlist(loc_vals) == 1)
        if (length(hits) == 1) names(loc_vals)[hits] else NA_character_
      }, .before = Country_Location
    ) %>%
    ungroup() %>%
    mutate(index = seq(n()), .before = 1)

  cov_dat <- purrr::map(1:nrow(sero_dat), function(sero_row) {
    
    sero_val <- sero_dat[sero_row, ]

    if (sero_val$active_location == "Country_Location") {
      
      masked_data     <- filter_points_in_country(spat_dat, sero_val$Country)
      masked_cov_data <- masked_data$masked_data %>% dplyr::select(-index)
      
      spat_dat.t <- masked_cov_data %>% summarise(
        across(where(is.numeric), ~ mean(.x, na.rm = TRUE)),
        across(where(is.factor), ~ {
          lv  <- levels(.x)
          idx <- match(.x, lv, nomatch = 0)               
          if (all(idx == 0)) return(factor(NA, levels = lv))
          mode_level <- lv[which.max(tabulate(idx, nbins = length(lv)))]
          factor(mode_level, levels = lv)               
        })
      ) %>% mutate(index = sero_val$index, .before = 1) %>% 
        dplyr::select(-x, -y)
      
      sero_joined           <- sero_val %>% left_join(., spat_dat.t)
      sero_joined$Longitude <- masked_data$centroid$x
      sero_joined$Latitude  <- masked_data$centroid$y
    
      sero_joined
      
    } else {
      
      ## Extract appropriate distance for this data point
      dista <- spatial_distance %>% pull(sero_val$active_location)
      
      ## Find the nearest neighbor point in the covaraite data to this sero data point
      coords2 <- as.matrix(sero_val[, c("Longitude", "Latitude")])
      coords1 <- as.matrix(spat_dat[, c("x", "y")])
      
      ## Find nearest neighbor
      nn_index <- get.knnx(coords1, coords2, k = 1)$nn.index[,1]  
      
      ## Figure out the coordinates to summarize
      center_loc <- spat_dat[nn_index, ] %>% dplyr::select(x, y)
      
      x_range <- seq(center_loc$x - dista/100, center_loc$x + dista/100, by = 0.01)
      x_range <- c(x_range[1], x_range[length(x_range)])
      y_range <- seq(center_loc$y - dista/100, center_loc$y + dista/100, by = 0.01)
      y_range <- c(y_range[1], y_range[length(y_range)])
      
      spat_dat.t <- spat_dat %>% 
        filter(x >= x_range[1], x <= x_range[2], y >= y_range[1], y <= y_range[2]) %>%
        dplyr::select(-c(index, x, y)) %>%
        summarise(
          across(where(is.numeric), ~ mean(.x, na.rm = TRUE)),
          across(where(is.factor), ~ {
            lv  <- levels(.x)
            idx <- match(.x, lv, nomatch = 0)               
            if (all(idx == 0)) return(factor(NA, levels = lv))
            mode_level <- lv[which.max(tabulate(idx, nbins = length(lv)))]
            factor(mode_level, levels = lv)               
          })
        ) %>% mutate(index = sero_val$index, .before = 1)
      
      sero_val %>% left_join(., spat_dat.t)
      
    }
      
  }) %>% do.call("rbind", .)
  
  cov_dat %<>%
    dplyr::select(-active_location, -contains("_Location")) %>%
    mutate(point_id = seq(n()), .before = 1) %>%
    dplyr::select(
      raw_id, N, y, Longitude, Latitude, Species, Outbreak_Numeric, all_of(covs_to_keep)
    ) %>% 
    mutate(
      Outbreak_Numeric = plyr::mapvalues(Outbreak_Numeric, from = c(1, 0), to = c("Near", "Between"))
    , Outbreak_Numeric = as.factor(Outbreak_Numeric)
    , soil_texture  = plyr::mapvalues(soil_texture, from = "UNK", to = "UNK_texture")
    , soil_drainage = plyr::mapvalues(soil_drainage, from = "UNK", to = "UNK_drainage")
      ) %>%
    ## Also include log N as a predictor
    filter(N > 0) %>%
    mutate(N_as_pred = log(N)) 
  
  cov_dat <- cov_dat[complete.cases(cov_dat), ]
  
  all_dat[all_dat$dataset == "seroprevalence_data",]$cleaned_data[[1]] <- cov_dat
  
  return(all_dat)
  
}

