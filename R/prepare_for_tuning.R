#' Prepare all needed objects for model tuning
#'
#'
#' @title prepare_for_tuning

#' @param this_quantile Quantile for this fit
#' @param rf_tune_pars tuning parameters for random forest
#' @param gbm_tune_pars tuning parameters for gbm
#' @param model_def model definition as a recipe
#' @return Tibble of search grid and other needs for model tuning
#' @author Morgan Kain
#' @export

prepare_for_tuning <- function(this_quantile, rf_tune_pars, gbm_tune_pars, model_def) {
  
  #### Define alternative models --------------------------------------------------
  ## gbm
  gbm_spec <- boost_tree(
    trees          = tune()
  , tree_depth     = tune()
  , learn_rate     = tune()
  , min_n          = tune()
  , loss_reduction = tune()
  , mtry           = tune()
  ) %>%
    set_engine("lightgbm", objective = "quantile", alpha = this_quantile, bagging_freq = 1) %>% 
    set_mode("regression")
  
  ## random forest
  rf_spec <- rand_forest(
    trees = tune()
    ## tune is a placeholder to note that this is a hyperparameter that will be included
    ## in the grid search + cross validation to find the best set of hyperparameters
  , mtry  = tune()
  , min_n = tune()
  ) %>%
    set_engine(
    "ranger"
  , quantreg   = TRUE
  ## Setting this as TRUE forces out-of-bag checking throwing lots of errors with 
   ## number of trees with quantile regression
  , keep.inbag = FALSE
  ## Not needed since we are doing a moderate number of CV folds 
  , oob.error  = FALSE
  ## Allow for re-sampling with replacement for trees
  , replace    = TRUE
  ## Some of the categorical covariates may be sensibly ordinal, but most maybe not
  , respect.unordered.factors = "partition"
  ## Model will throw a warning if importance != "none" for hyperparameter tuning, but
   ## still shouldn't be an issue. *could* update to set to "partition" after picking
   ## hyperparameters, but seems fine to keep for now
  , importance = "impurity_corrected"
  ) %>% 
    set_mode("regression")
  
  #### Build a "workflow" -----------------------------------------------------------
  gbm_wf <- workflow() %>%
    add_recipe(model_def) %>%
    add_model(gbm_spec) %>% 
    add_case_weights(weights)
  
  rf_wf  <- workflow() %>%
    add_recipe(model_def) %>%
    add_model(rf_spec) %>% 
    add_case_weights(weights)
  
  #### Hyperparameter search and tuning grid ----------------------------------------
  rf_grid <- with(rf_tune_pars, grid_max_entropy(
    trees(range = c(tree_min, tree_max))
  , mtry(range = c(mtry_min, mtry_max))
  , min_n(range = c(minn_min, minn_max))
  , sample_prop(range = c(samp_min, samp_max))
  , size = size))
  
  rf_grid <- filter_grid(rf_grid, "rf")
  
  gbm_grid <- with(gbm_tune_pars,
                   grid_max_entropy(
                       trees(range = c(tree_min, tree_max))
                     , tree_depth(range = c(tree_dep_min, tree_dep_max))
                     , learn_rate(range = c(learn_rate_min, learn_rate_max), trans = NULL)
                     , min_n(range = c(minn_min, minn_max))
                     , loss_reduction(range = c(loss_red_min, loss_red_max), trans = NULL)
                     , mtry(range = c(mtry_min, mtry_max))
                     , sample_prop(range = c(samp_min, samp_max))
                     , size = size))
  
  gbm_grid <- filter_grid(gbm_grid, "gbm")
  
  return(
    tibble(
      Method     = c("rf", "gbm")
    , quantile   = this_quantile
    , model_spec = list(rf_spec, gbm_spec)
    , workflow   = list(rf_wf, gbm_wf)
    , tune_grid  = list(rf_grid, gbm_grid)
    )
  )

}

