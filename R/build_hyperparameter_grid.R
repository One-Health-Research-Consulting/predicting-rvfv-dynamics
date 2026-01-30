#' Build a hyperparameter grid and save it for repeat use
#'
#'
#' @title build_hyperparameter_grid

#' @param rf_tune_pars rf_tune_pars
#' @param grid_path path to previously saved parameter grid
#' @param overwrite boolean to overwrite or generate a new hyperparameter grid
#' @param seed 
#' @return Tibble of search grid and other needs for model tuning
#' @author Morgan Kain
#' @export

build_hyperparameter_grid <- function(rf_tune_pars, grid_path, overwrite, seed) {
  
  #### Hyperparameter search and tuning grid --------------------------------------
  
  set.seed(seed)
  hyper_id  <- stringi::stri_rand_strings(1, length = 15, pattern = "[A-Za-z0-9]")
  grid_path <- paste(grid_path, "_", hyper_id, ".Rds", sep = "")
  
  ## load previously saved if available for consistency
   ## Check if saved file exists and not overwrite
  if (file.exists(grid_path) & !overwrite) {
    
    rf_grid <- readRDS(grid_path)
    
  } else {
    
    rf_grid <- with(rf_tune_pars, grid_space_filling(
      trees(range = c(tree_min, tree_max))
      , mtry(range = c(mtry_min, mtry_max))
      , min_n(range = c(minn_min, minn_max))
      , sample_prop(range = c(samp_min, samp_max))
      , tree_depth(range = c(depth_min, depth_max))
      , size = size))
    
    rf_grid <- rf_grid %>% 
      rename(
        max.depth       = tree_depth
      , sample.fraction = sample_size
      ) %>% filter_grid(., 60)
    
    saveRDS(rf_grid, grid_path)
    
  }
  
  return(
    tibble(
      rf_grid = rf_grid %>% list()
    , grid_id = hyper_id
    )
  )
  
}
