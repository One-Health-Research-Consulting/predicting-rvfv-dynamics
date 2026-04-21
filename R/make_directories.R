#' Make all needed directories if they do not yet exist
#'
#'
#' @title make_directories

#' @param needed_directories
#' @return vector of paths
#' @author Morgan Kain
#' @export

make_directories <- function(needed_directories) {
  
  purrr::map(needed_directories, .f = function(i) {
    if (!dir.exists(i)) { dir.create(i) }
    return(i)
  }) %>% unlist()
  
}
