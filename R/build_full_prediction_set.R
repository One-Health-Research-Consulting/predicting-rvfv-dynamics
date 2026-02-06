#' Build Full Prediction Set. Build full Africa covaraite set for prediction
#'
#'
#' @title build_full_prediction_set

#' @param dat full Africa exported spatial covariates
#' @param species species for which to make full-Africa predictions
#' @param covs_to_keep same covariates as used in the function finalize_data
#'
#' @return tibble of cleaned data
#' @author Morgan Kain
#' @export

build_full_prediction_set <- function(dat, species, covs_to_keep) {
  
  dat %<>% 
    mutate(
     soil_texture  = plyr::mapvalues(soil_texture, from = "UNK", to = "UNK_texture")
   , soil_drainage = plyr::mapvalues(soil_drainage, from = "UNK", to = "UNK_drainage")
    )
  
  ## Load csv of covariates to use
  covs_to_keep <- read.csv(covs_to_keep) %>% pull(covs_to_keep)
  
  modified_dat <- expand.grid(Species = species, index = unique(dat$index))
  modified_dat <- data.frame(Species = modified_dat$Species, index = modified_dat$index)
  
  modified_dat %<>% 
    left_join(
      .
    , dat %>% dplyr::select(index, x, y, all_of(covs_to_keep)) %>%
      rename(lon = x, lat = y))
  
  modified_dat %>% 
    group_by(index) %>% 
    mutate(point_id = seq(n()), .before = 1) %>%
    ungroup() %>% 
    mutate(point_id = point_id + (index - 1) * n_distinct(point_id))
  
}
