#' Prepare map covariates
#'
#'
#' @title prepar_covariates

#' @param source_names names of data files (all .parquet)
#'
#' @return Tibble of all covariates
#' @author Morgan Kain
#' @export

prepare_covariates <- function(source_names) {

  sfunc <- function(x){scale(x)[, 1]}
  
  tf  <- read_parquet(source_names) 
  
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
  
  tf %<>% mutate(across(!c(x, y, all_of(fact_cols)), sfunc))
  
  ## Third, convert character columns to factors
  tf %<>% mutate(across(where(is.character), as.factor))
  
  ## Finally, add an index column, which is needed for this pipeline
  tf %<>% mutate(index = seq(n()), .before = 1)
  
  return(tf)
  
}

