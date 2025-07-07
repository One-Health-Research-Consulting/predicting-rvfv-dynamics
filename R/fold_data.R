#' Establish cross validation folds of training data for model tuning
#'
#'
#' @title fold_data

#' @param train_data Training data (split off of the full dataset from function split_data)
#' @param n_folds Number of cross validation folds for model tuning
#' @return Tibble of parsnip recipe and cv folds
#' @author Morgan Kain
#' @export

fold_data <- function(train_data, n_folds) {
  
  #### Create a "recipe" (the model) ----------------------------------------------
  quant_recipe <- recipe(y ~ ., data = train_data)
  
  #### Create a "recipe" (the model) ----------------------------------------------
  cv_folds <- vfold_cv(train_data, v = n_folds)
  
  return(
    tibble(
      quant_recipe = quant_recipe %>% list()
    , cv_folds     = cv_folds %>% list()
    )
  )
  
}

