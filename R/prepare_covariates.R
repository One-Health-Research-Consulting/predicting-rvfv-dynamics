#' Prepare map covariates
#'
#'
#' @title prepar_covariates

#' @param source_names names of data files (all .parquet)
#' @param africa_rast raster of the african continent to mask values outside of the continent
#'
#' @return Tibble of all covariates
#' @author Morgan Kain
#' @export

prepare_covariates <- function(source_names, africa_rast) {

  ## First, mask to Africa
  AF  <- readRDS("data/Africa_raster_template.Rds") %>% terra::unwrap()
  tf  <- read_parquet(source_names) 
  
  ## Convert data to a SpatVector
  tf.p <- terra::vect(tf, geom = c("x", "y"), crs = terra::crs(AF))
  
  ## Extract values from the raster at the point locations (NAs outside of bounds to mask)
  raster_values <- terra::extract(AF, tf.p)
  
  ## Filter data to only include points within Africa
  tf <- tf[!is.na(raster_values$layer), ]  
  
  
  ## Then clean up the factors and continuous covariates
  sfunc <- function(x){scale(x)[, 1]}
  
  land_cols <- c("trees", "grassland", "shrubs", "cropland", "built",
                 "bare", "snow", "water", "wetland", "mangroves", "moss")
  
  ## First figure out what the predominant landcover type is
  tf %<>%
    rowwise() %>%
    mutate(dominant_landcover = land_cols[which.max(c_across(all_of(land_cols)))[1]]) %>%
    ungroup() %>%
    dplyr::select(-all_of(land_cols))
  
  ## Second, scale continuous covariates
  fact_cols <- names(tf)[grep("factor|character", sapply(tf, class))]
  
 # tf %<>% mutate(across(!c(x, y, all_of(fact_cols)), sfunc))
  
  ## Third, convert character columns to factors
  tf %<>% mutate(across(where(is.character), as.factor))
  
  ## Finally, add an index column, which is needed for this pipeline
  tf %<>% mutate(index = seq(n()), .before = 1)
  
  return(tf)
  
}

