#' Build Full Prediction Set. Build full Africa covaraite set for prediction
#'
#'
#' @title build_full_prediction_set

#' @param dat full Africa exported spatial covariates
#' @param species species for which to make full-Africa predictions
#' @param outbreak Outbreak_Numeric from the seroprevalence data
#' @param covs_to_keep same covariates as used in the function finalize_data
#' @param fitted_data data actually used to fit the model against which to check alignment
#'
#' @return tibble of cleaned data
#' @author Morgan Kain
#' @export

build_full_prediction_set <- function(dat, species, outbreak, covs_to_keep, fitted_data) {
  
  dat %<>% 
    mutate(
     soil_texture  = plyr::mapvalues(soil_texture, from = "UNK", to = "UNK_texture")
   , soil_drainage = plyr::mapvalues(soil_drainage, from = "UNK", to = "UNK_drainage")
    )
  
  ## Load csv of covariates to use
  covs_to_keep <- read.csv(covs_to_keep) %>% pull(covs_to_keep)
  
  modified_dat <- expand.grid(
    Species          = species
  , Outbreak_Numeric = outbreak
  , index            = unique(dat$index)
  )
  
  modified_dat <- data.frame(
    Species          = modified_dat$Species
  , Outbreak_Numeric = modified_dat$Outbreak_Numeric
  , index            = modified_dat$index
  )
  
  modified_dat %<>% 
    left_join(
      .
    , dat %>% dplyr::select(index, x, y, all_of(covs_to_keep)) %>%
      rename(lon = x, lat = y)
    )
  
  modified_dat %>% 
    group_by(index) %>% 
    mutate(point_id = seq(n()), .before = 1) %>%
    ungroup() %>% 
    mutate(point_id = point_id + (index - 1) * n_distinct(point_id))
  
}
