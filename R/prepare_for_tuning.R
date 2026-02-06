#' Prepare all needed objects for model tuning
#'
#'
#' @title prepare_for_tuning

#' @param all_quantiles Set of quantiles
#' @param model_def model definition as a recipe
#' @param hypergrid hyperparameter grid generated in another target
#' @return Tibble of search grid and other needs for model tuning
#' @author Morgan Kain
#' @export

prepare_for_tuning <- function(all_quantiles, model_def, hypergrid) {
  
  #### Set up model---- -----------------------------------------------------------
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
  ## Some additional tuning options that are not handled by parnsip::rand_forest()
  , sample.fraction = tune()    
  , max.depth       = tune()       
  ## Some of the categorical covariates may be sensibly ordinal, but most maybe not
  , respect.unordered.factors = "partition"
  ## Some corner case modeling issues for prediction have been popping up when estimating
   ## variable importance, so setting this to none for the main workflow. Setting up a 
   ## separate workflow for ranger random forest for esimating variable importance 
  , importance = "none"
  ) %>% 
    set_mode("regression")
  
  #### Build a "workflow" ---------------------------------------------------------
  rf_wf  <- workflow() %>%
    add_recipe(model_def) %>%
    add_model(rf_spec) %>% 
    add_case_weights(case_wt)
  
  return(
    tibble(
      Method     = "rf"
    , quantile   = all_quantiles %>% list()
    , model_spec = rf_spec %>% list()
    , workflow   = rf_wf   %>% list()
    , tune_grid  = hypergrid %>% list()
    )
  )

}

#' Prepare RF workflow specifically for getting variable importance for the final model
#'
#'
#' @title rf_workflow_for_vi

#' @param model_def model definition as a recipe
#' @param this_quantile Quantile for this fit
#' @param best_set Best set of hyperparameters
#' @return Tibble of workflows and quantiles for full model fit for variable importance
#' @author Morgan Kain
#' @export

rf_workflow_for_vi <- function(model_def, best_set) {
  
  pset <- best_set %>% dplyr::select(params) %>% unnest(cols = c(params))
  
  all_wf <- purrr::map(1:nrow(pset), .f = function(i){
    
  rf_spec_diagnostic <- rand_forest(
    ## Use tuned values
    trees       = pset[i, ]$trees   
  , mtry        = pset[i, ]$mtry
  , min_n       = pset[i, ]$min_n
  ) %>%
    set_mode("regression") %>%
    set_engine(
      "ranger"
    , quantreg = FALSE                       
    , importance = "impurity_corrected"  
    , sample.fraction = pset[i, ]$sample.fraction
    , max.depth       = pset[i, ]$max.depth
    , respect.unordered.factors = "partition"
    , oob.error = TRUE                     
    , keep.inbag = FALSE
    , replace = TRUE                          
    )
  
  rf_wf_diagnostic <- workflow() %>%
    add_recipe(model_def) %>%
    add_model(rf_spec_diagnostic) %>% 
    add_case_weights(case_wt)
  
  tibble(
    quantile   = pset[i, ]$quantile
  , eval_scale = pset[i, ]$eval_scale
  , lambda     = pset[i, ]$lambda
  , best_set   = pset[i, -c(1:3)] %>% list()
  , adj_wf     = rf_wf_diagnostic %>% list()
  )
  
  }) %>% bind_rows()
  
  return(all_wf)

}

