#' Import Data. Bring in raw serology datasets and case datasets and clean them
#'
#'
#' @title clean_data

#' @param data_files vector of names of needed data files
#'
#' @return nested tibble of raw data 
#' @author Morgan Kain
#' @export

import_data <- function(data_files) {
  
  all_data <- tibble(
    dataset  = data_files 
  , raw_data = NA
  )
  
  imported_data <- sapply(all_data$dataset, FUN = function(x) {
    read.csv(paste("data/", x[1], ".csv", sep = ""))
  })
  
  all_data$raw_data <- imported_data
  
  return(all_data)
  
}
