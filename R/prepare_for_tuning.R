#' Prepare all needed objects for model tuning
#'
#'
#' @title prepare_for_tuning

#' @param this_quantile Quantile for this fit
#' @param folded_data recipe and cv folds from fold_data
#' @param rf_tune_pars tuning parameters for random forest
#' @param gbm_tune_pars tuning parameters for gbm
#' @return Tibble of search grid and other needs for model tuning
#' @author Morgan Kain
#' @export

prepare_for_tuning <- function(this_quantile, folded_data, rf_tune_pars, gbm_tune_pars) {
  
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
    set_engine("lightgbm", objective = "quantile", alpha = this_quantile) %>% 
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
  , keep.inbag = TRUE
  , importance = "permutation") %>% 
    set_mode("regression")
  
  #### Build a "workflow" -----------------------------------------------------------
  gbm_wf <- workflow() %>%
    add_recipe(folded_data$quant_recipe[[1]]) %>%
    add_model(gbm_spec) %>% 
    add_case_weights(weights)
  
  rf_wf  <- workflow() %>%
    add_recipe(folded_data$quant_recipe[[1]]) %>%
    add_model(rf_spec) %>% 
    add_case_weights(weights)
  
  #### Hyperparameter search and tuning grid ----------------------------------------
  rf_grid <- with(rf_tune_pars, grid_regular(
    trees(range = c(tree_min, tree_max))
  , mtry(range = c(mtry_min, mtry_max))
  , min_n(range = c(minn_min, minn_max))
  , levels = n_fr_grid_levels))
  
  ## Not entirely sure how many of these tuning parameters are necessary and over
  ## what parameter space
  ## trees	-- Total boosting rounds -- More trees = better fit, longer runtime
  ## tree_depth -- Max depth of individual trees -- Deeper = more complex interactions
  ## learn_rate -- Step size for boosting updates -- Small = slow learning, stable
  ## min_n -- Min number of obs per leaf -- Higher = more smoothing
  ## loss_reduction -- Min gain required to make split -- Controls tree growth
  ## mtry -- features to sample at each split -- Higher = more flexible
  gbm_grid <- with(gbm_tune_pars,
                   grid_space_filling(
                     trees(range = c(tree_min, tree_max))
                     , tree_depth(range = c(tree_dep_min, tree_dep_max))
                     , learn_rate(range = c(learn_rate_min, learn_rate_max), trans = NULL)
                     , min_n(range = c(minn_min, minn_max))
                     , loss_reduction(range = c(loss_red_min, loss_red_max))
                     , mtry(range = c(mtry_min, mtry_max))
                     , size = 20))
  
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

