#' Test Methods. Some initial exploration of alternative machine learning methods
#' for quantile regression using simulated data. Mostly for some initial exposure
#' for me (Morgan). Much taken from 
#' https://mdneuzerling.com/post/machine-learning-pipelines-with-tidymodels-and-targets/
#'
#' TO DO: Expand methods to fit over alternative hyper-parameter model specifications
#'
#' @title test_methods

#' @param sim_data Simulated data from function simulate_example_data
#' @param target_quantile What quantile to fit to
#' @param holdout_proportion Proportion of data to hold out for testing model fit
#' @param num_best Number of top ranked trained models to use to predict on out of sample data
#' @param rf_tune_pars Data frame of parameters for the rf model fit
#' @param gbm_tune_pars Data frame of parameters for the gbm model fit
#' @param 
#' @param 
#' @return Tibble of some fitted models and diagnostic figures
#' @author Morgan Kain
#' @export

test_methods <- function(sim_data, target_quantile, holdout_proportion, num_best, rf_tune_pars, gbm_tune_pars) {
  
  #### Build a container to hold output -------------------------------------------
  model_fit_container <- tibble(
    model           = "Parametric"
  , mid_fit         = NA
  , upr_fit         = NA
  , mid_vi          = NA
  , upr_vi          = NA
  , prediction_plot = NA)
  
  qname         <- paste("Q", paste(target_quantile*100, "%", sep = ""), sep = "")
  
  #### Fit quantile regression (parametric) on transformed data -------------------
  model.m <- rq(
      y ~ x1 + x2 + x3
    , data    = sim_data$simulated_data[[1]]
    , tau     = target_quantile[1]
    , weights = n)
  
  model.u <- rq(
      y ~ x1 + x2 + x3
    , data    = sim_data$simulated_data[[1]]
    , tau     = target_quantile[2]
    , weights = n)
  
  x1_range <- seq(-2, 3, by = 0.1)
  
  predvals.m <- data.frame(x1 = x1_range) %>% 
    mutate(
      predvals_raw = predict(
        model.m
        , newdata = data.frame(
            x1 = x1
          , x2 = 0
          , x3 = 0
        ))
    ) %>% mutate(predvals = plogis(predvals_raw))
  
  predvals.u <- data.frame(x1 = x1_range) %>% 
    mutate(
      predvals_raw = predict(
        model.u
        , newdata = data.frame(
            x1 = x1
          , x2 = 0
          , x3 = 0
        ))
    ) %>% mutate(predvals = plogis(predvals_raw))
  
  pgg1 <- sim_data$summary_plot[[1]] + 
    geom_line(data = predvals.m, aes(x1, predvals)) +
    geom_line(data = predvals.u, aes(x1, predvals), colour = "firebrick3")
  
  ## Store in output container
  model_fit_container$mid_fit <- predvals.m %>% list()
  model_fit_container$upr_fit <- predvals.u %>% list()
  model_fit_container$prediction_plot <- pgg1 %>% list()
  
  #### Prep data for tree based options -------------------------------------------
  sim_data.f <- sim_data$simulated_data[[1]] 
  sim_data   <- sim_data.f %>% 
    dplyr::select(-y_prop) %>% 
    dplyr::select(-c(linpred, epi_p, epi, active_epi, has_rift)) %>% 
    mutate(weights = frequency_weights(n)) %>%
    dplyr::select(-n)
  
  #### Split data into training and test sets -------------------------------------
  data_split <- initial_split(sim_data, prop = 1 - holdout_proportion)
  train_data <- training(data_split)
  test_data  <- testing(data_split)
  
  #### Create a "recipe" (the model) ----------------------------------------------
  quant_recipe <- recipe(y ~ ., data = train_data)
  
  #### Set up resampling ------------------------------------------------------------
  cv_folds <- vfold_cv(train_data, v = rf_tune_pars$n_cv_folds)
  
  #### Set up to fit different quantiles ------------------------------------------
  for (qq in seq_along(target_quantile)) {
    
  this_quantile <- target_quantile[qq]
  
  #### Set up custom quantile loss function ---------------------------------------
   ## NOTE: This is crap. Cant figure out how to not hard code the quantile into the
   ## function and source with global values is weird. So for now just need to work
   ## outside of targets
   source("R_source/pinball_loss.R")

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
    add_recipe(quant_recipe) %>%
    add_model(gbm_spec) %>% 
    add_case_weights(weights)
  
  rf_wf  <- workflow() %>%
    add_recipe(quant_recipe) %>%
    add_model(rf_spec) %>% 
    add_case_weights(weights)
  
  #### Hyperparameter search and tuning grid ----------------------------------------
  #rf_params <- parameters(rf_spec) %>% update(mtry = finalize(mtry(), train_data))
  #rf_grid   <- grid_regular(rf_params, levels = rf_tune_pars$n_fr_grid_levels)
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
  
  #### Model fitting ----------------------------------------------------------------
  
  ## Random Forest
   ## tune grid refits the model across a grid of hyperparameters and evaluates model
   ## fit using cross validation. The goal here is to find the best set of hyperparameters
   ## that minimizes the loss function (here the pinball loss because we are doing quantile regression)
  ## Specifying metrics = pinball loss here causes the predictive performance on the cv folds to be
   ## calculated using the pinball loss
  tuned_rf <- tune_grid(
    rf_wf
  , resamples = cv_folds
  , grid      = rf_grid
  , metrics   = metrics)

  ## GBM
  tuned_gbm <- tune_grid(
    gbm_wf
  , resamples = cv_folds
  , grid      = gbm_grid
  , metrics   = metrics
  , control   = control_grid(save_pred = TRUE))

  ## So far I have found that despite lower pinball loss for GBM during CV than for RF,
   ## because of how the two different models make predictions, the predictions from GBM on
   ## the holdout data are much more noisy than those from RF. It could make sense to use
   ## a range of tuned hyperparameter sets, estimate loss on the holdout data and select the
   ## best overall model as this second phase.
  ## It is possible for GBM predictions to not be the best from the model with the lowest loss during CV
   ## 1) Cross-validation performance has variance. A model might get lucky on the folds it saw.
   ## 2) The search is noisy. In many models (especially LightGBM), small changes in hyperparameters can give similar CV loss, but different predictions.
   ## 3) Overfitting to folds. Tuning many parameters increases the chance of overfitting to the resamples even though they’re held out from training.
  
  if (num_best == 1) {
    
    ## RF
    ## select best identifies the set of hyperparameters that leads to the minimal loss
    best_rf          <- select_best(tuned_rf, metric = "pinball")
    ## Update the workflow object with the best set of hyperparameters
    final_rf_wf      <- finalize_workflow(rf_wf, best_rf)
    ## Use the entire training dataset to fit the model before testing on holdout data
    final_rf_fit     <- final_rf_wf %>% fit(data = train_data)
    ## Extract model fit out of the parsnip ecosystem for making predictions
    rf_extracted_fit <- extract_fit_parsnip(final_rf_fit)
    
    ## Extract Variable Importance
    vi_rf  <- enframe(rf_extracted_fit$fit$variable.importance, name = "variable", value = "importance")
    
    preds_rf_test <- predict(
      rf_extracted_fit$fit
    , data      = test_data
    , type      = "quantiles"
    , quantiles = this_quantile)
    
    pred_tibble_rf        <- as_tibble(preds_rf_test$predictions)
    names(pred_tibble_rf) <- qname[qq]
    rf_pred <- pred_tibble_rf %>% 
      mutate(Method = "rf") %>% 
      cbind(., test_data %>% dplyr::select(y, weights)) %>%
      mutate(model_id = 1, .before = 1)
    
    top_rf <- best_rf %>% 
      mutate(pinball = rf_pred %>% 
               summarize(pinball = pinball_impl(truth = y, estimate = get(qname[qq]), case_weights = NULL)) %>% pull(pinball)
             , .before = 1)
      
    ## GBM
    best_gbm          <- select_best(tuned_gbm, metric = "pinball")
    final_gbm_wf      <- finalize_workflow(gbm_wf, best_gbm)
    final_gbm_fit     <- fit(final_gbm_wf, data = train_data)
    gbm_extracted_fit <- extract_fit_parsnip(final_gbm_fit)$fit
    
    ## Extract variable importance
    vi_gbm <- lgb.importance(gbm_extracted_fit)
    
    gbm_pred <- predict(
      final_gbm_fit
    , new_data = test_data
    ) %>% as_tibble() %>% 
      rename(!!qname[qq] := 1) %>%
      mutate(Method = "gbm") %>% 
      cbind(., test_data %>% dplyr::select(y, weights)) %>%
      mutate(model_id = 1, .before = 1)
    
    top_gbm <- best_gbm %>% 
      mutate(pinball = gbm_pred %>% 
             summarize(pinball = pinball_impl(truth = y, estimate = get(qname[qq]), case_weights = NULL)) %>% pull(pinball)
           , .before = 1)
    
  } else if (num_best > 1) {
    
    ## RF
    top_rf <- show_best(tuned_rf, metric = "pinball", n = 5) %>%
      mutate(model_id = seq(n()), .before = 1)
    
    rf_pred.l <- sapply(1:num_best, function(i) {
      wf_i    <- finalize_workflow(rf_wf, top_rf[i, ])
      mod_i   <- wf_i %>% fit(data = train_data)
      mod_i.e <- extract_fit_parsnip(mod_i)
      
      vi_rf  <- enframe(mod_i.e$fit$variable.importance, name = "variable", value = "importance")
      
      preds_rf.t <- predict(
          mod_i.e$fit
        , data      = test_data
        , type      = "quantiles"
        , quantiles = this_quantile)
      
      pred_tibble_rf.t        <- as_tibble(preds_rf.t$predictions)
      names(pred_tibble_rf.t) <- qname[qq]
      pred_tibble_rf.t        %<>% 
        mutate(Method = "rf") %>% 
        cbind(., test_data %>% dplyr::select(y, weights))
      
      return(
        list(
          pred_tibble_rf.t %>% mutate(model_id = i, .before = 1)
        , vi_rf %>% mutate(model_id = i, Method = "rf", .before = 1)
        )
      )
    })
    
    rf_pred <- do.call("rbind", rf_pred.l[1, ])
    vi_rf   <- do.call("rbind", rf_pred.l[2, ])
    
    top_rf %<>% 
      left_join(
        .
        , rf_pred %>% group_by(model_id) %>%
          summarize(pinball = pinball_impl(truth = y, estimate = get(qname[qq]), case_weights = NULL))
      )
    
    ## GBM
    top_gbm <- show_best(tuned_gbm, metric = "pinball", n = 5) %>%
      mutate(model_id = seq(n()), .before = 1)

    gbm_pred.l <- sapply(1:num_best, function(i) {
      wf_i    <- finalize_workflow(gbm_wf, top_gbm[i, ])
      mod_i   <- wf_i %>% fit(data = train_data)
      mod_i.e <- extract_fit_parsnip(mod_i)$fit
      preds   <- predict(mod_i, new_data = test_data)
      
      vi_gbm <- lgb.importance(mod_i.e)
      
      pred_out <- data.frame(model_id = i, pred = preds %>% unlist(), y = test_data$y, weights = test_data$weights) %>%
        rename(!!qname[qq] := pred) %>% mutate(Method = "gbm", .before = y)
      
      return(
        list(
          pred_out
        , vi_gbm %>% mutate(model_id = i, Method = "rf", .before = 1)
        )
      )
    })
    
    gbm_pred <- do.call("rbind", gbm_pred.l[1, ])
    vi_gbm   <- do.call("rbind", gbm_pred.l[2, ])

    top_gbm %<>% 
      left_join(
        .
      , gbm_pred %>% group_by(model_id) %>%
          summarize(pinball = pinball_impl(truth = y, estimate = get(qname[qq]), case_weights = NULL))
      )

  } else {
    "Choose a positive value for num_best"
  }
  
  #### Explore Model Output ---------------------------------------------------------
  
  pred_compare_test <- rbind(
    rf_pred 
  , gbm_pred 
  ) %>% 
    left_join(., test_data) %>% 
    mutate(
      Seroprevalence = plogis(y)
    , true_U       = ifelse(Seroprevalence > quantile(Seroprevalence, target_quantile), 1, 0) %>% as.factor()
   ) %>% pivot_longer(
    -c(model_id, Method, weights, x1, x2, x3, y, Seroprevalence, true_U) 
    , names_to  = "Quantile"
    , values_to = "Prediction"
  ) %>% mutate(Prediction = plogis(Prediction))
  
  if (qq == 1) {
    
  pred_compare_test.f <- pred_compare_test
    
  model_fit_container <- rbind(
    model_fit_container
    , tibble(
        model           = "RF"
      , mid_fit         = top_rf %>% list()
      , upr_fit         = NA
      , mid_vi          = vi_rf %>% list()
      , upr_vi          = NA
      , prediction_plot = NA)
  )
  
  model_fit_container <- rbind(
    model_fit_container
    , tibble(
        model           = "GBM"
      , mid_fit         = top_gbm %>% list()
      , upr_fit         = NA
      , mid_vi          = vi_gbm %>% list()
      , upr_vi          = NA
      , prediction_plot = NA)
  )
  
  } else {
    
    pred_compare_test.f <- rbind(pred_compare_test.f, pred_compare_test)

    model_fit_container$upr_fit[2] <- top_rf %>% list()
    model_fit_container$upr_fit[3] <- top_gbm %>% list()
    
    model_fit_container$upr_vi[2] <- vi_rf %>% list()
    model_fit_container$upr_vi[3] <- vi_gbm %>% list()

  }
  }
  
  prediction_matrix <- pred_compare_test.f %>% 
    filter(model_id == 1) %>% 
    dplyr::select(-c(model_id, weights, y, true_U)) %>%
    pivot_wider(names_from = Quantile, values_from = Prediction)
  
  rfpgg <- pred_compare_test.f %>% filter(Method == "rf") %>% {
    ggplot(., aes(x1, Prediction)) +
      geom_point(
        data = train_data %>% mutate(Seroprevalence = plogis(y))
        , aes(x1, Seroprevalence)
        , alpha = 0.3
      ) +
      geom_point(
        aes(colour = Quantile)
        , shape = 2
        , size = 3
      ) +
      geom_vline(
        aes(xintercept = x1)
        , colour = "firebrick3"
        , alpha = 0.1
      ) +
      scale_colour_brewer(palette = "Dark2") +
      geom_line(data = rbind(
        predvals.m %>% mutate(Quantile = qname[1])
      , predvals.u %>% mutate(Quantile = qname[2])
      ), aes(x1, predvals, colour = Quantile)) +
      geom_line(
        data = train_data %>% mutate(x1r = plyr::round_any(x1, 0.4)) %>% 
          group_by(x1r) %>% summarize(uQ = quantile(plogis(y), 0.80))
        , aes(x1r, uQ)
      ) + facet_wrap(~model_id)
  }
  
  gbmpgg <- pred_compare_test.f %>% filter(Method == "gbm") %>% {
    ggplot(., aes(x1, Prediction)) +
    geom_point(
      data = train_data %>% mutate(Seroprevalence = plogis(y))
    , aes(x1, Seroprevalence)
    , alpha = 0.3
      ) +
    geom_point(
      aes(colour = Quantile)
    , shape = 2
    , size = 3
    ) +
    geom_vline(
        aes(xintercept = x1)
      , colour = "firebrick3"
      , alpha = 0.1
    ) +
    scale_colour_brewer(palette = "Dark2") +
    geom_line(data = rbind(
      predvals.m %>% mutate(Quantile = qname[1])
    , predvals.u %>% mutate(Quantile = qname[2])
    ), aes(x1, predvals, colour = Quantile)) +
    geom_line(
      data = train_data %>% mutate(x1r = plyr::round_any(x1, 0.4)) %>% 
        group_by(x1r) %>% summarize(uQ = quantile(plogis(y), 0.80))
      , aes(x1r, uQ)
    ) + facet_wrap(~model_id)
}
  
  model_fit_container$prediction_plot[2] <- rfpgg %>% list()
  model_fit_container$prediction_plot[3] <- gbmpgg %>% list()
  
  pred_compare_test_cor <- pred_compare_test.f %>%
    pivot_wider(
      c(model_id, Method, weights, x1, x2, x3, y, Seroprevalence, true_U) 
      , names_from  = "Quantile"
      , values_from = "Prediction"
    ) 
  
  corrpgg <- pred_compare_test_cor %>% 
    left_join(sim_data.f) %>%
    mutate(epi = as.factor(epi)) %>% {
      ggplot(., aes(get(qname[1]), get(qname[2]))) + 
        geom_point(aes(colour = epi)) +
        scale_colour_brewer(
          palette = "Set1"
        , name    = "Regime"
        , labels  = c("Hyperendemic", "Epidemic")
        ) +
        xlab("Predicted Median") +
        ylab("Predicted Upper Quantile") + 
        facet_wrap(~Method)
    }
  
  output_container <- tibble(
    output = "qM-qU Correlation"
  , data   = pred_compare_test_cor %>% list()
  , plot   = corrpgg %>% list()
  ) %>% rbind(
    .
  , tibble(
    output = "Raw Predictions"
  , data   = pred_compare_test.f %>% list()
  , plot   = NA
  ))
  
  ## Some diagnostic plots
  hist1 <- pred_compare_test.f %>% 
    filter(model_id == 1, Quantile == qname[1]) %>% {
      ggplot(., aes(x = Prediction)) + 
        geom_histogram(bins = 30, fill = "dodgerblue3") +
        facet_wrap(~Method) +
        geom_vline(xintercept = quantile(test_data$y %>% plogis(), target_quantile[1])
                   , colour = "firebrick3") +
        geom_vline(data = pred_compare_test.f %>% 
                     filter(model_id == 1, Quantile == qname[1]) %>% 
                     group_by(Method) %>% 
                     summarize(m = quantile(Prediction, target_quantile[1]))
                   , aes(xintercept = m)
                   , colour = "dodgerblue3") +
        geom_histogram(
          data = test_data
          , aes(x = plogis(y))
          , alpha = 0.3, fill = "firebrick3"
        ) +
        theme(
          axis.text.x = element_text(size = 12)
          , axis.text.y = element_text(size = 12)
        )
    }
  
  hist2 <- pred_compare_test.f %>% 
    filter(model_id == 1, Quantile == qname[2]) %>% {
      ggplot(., aes(x = Prediction)) + 
        geom_histogram(bins = 30, fill = "dodgerblue3") +
        facet_wrap(~Method) +
        geom_vline(xintercept = quantile(test_data$y %>% plogis(), target_quantile[2])
                   , colour = "firebrick3") +
        geom_vline(data = pred_compare_test.f %>% 
                     filter(model_id == 1, Quantile == qname[2]) %>% 
                     group_by(Method) %>% 
                     summarize(m = quantile(Prediction, target_quantile[2]))
                   , aes(xintercept = m)
                   , colour = "dodgerblue3") +
        geom_histogram(
          data = test_data
          , aes(x = plogis(y))
          , alpha = 0.3, fill = "firebrick3"
        ) +
        theme(
          axis.text.x = element_text(size = 12)
          , axis.text.y = element_text(size = 12)
        )
    }
  
  hist.gg <- gridExtra::grid.arrange(hist1, hist2, ncol = 1)
  
  scatter1 <- pred_compare_test.f %>% 
    filter(model_id == 1, Quantile == qname[1]) %>% {
      ggplot(., aes(x = Seroprevalence, y = Prediction)) + 
        geom_point() +
        facet_wrap(~Method) +
        geom_vline(xintercept = quantile(test_data$y %>% plogis(), target_quantile[1]), colour = "firebrick3") +
        geom_hline(data = pred_compare_test.f %>% 
                     filter(model_id == 1, Quantile == qname[1]) %>% 
                     group_by(Method) %>% 
                     summarize(m = quantile(Prediction, target_quantile[1]))
                   , aes(yintercept = m)
                   , colour = "dodgerblue3") +
        geom_abline(intercept = 0, slope = 1) +
        theme(
          axis.text.x = element_text(size = 12)
        , axis.text.y = element_text(size = 12)
        )
    }
  
  scatter2 <- pred_compare_test.f %>% 
    filter(model_id == 1, Quantile == qname[2]) %>% {
      ggplot(., aes(x = Seroprevalence, y = Prediction)) + 
        geom_point() +
        facet_wrap(~Method) +
        geom_vline(xintercept = quantile(test_data$y %>% plogis(), target_quantile[2]), colour = "firebrick3") +
        geom_hline(data = pred_compare_test.f %>% 
                     filter(model_id == 1, Quantile == qname[2]) %>% 
                     group_by(Method) %>% 
                     summarize(m = quantile(Prediction, target_quantile[2]))
                   , aes(yintercept = m)
                   , colour = "dodgerblue3") +
        geom_abline(intercept = 0, slope = 1) +
        theme(
          axis.text.x = element_text(size = 12)
        , axis.text.y = element_text(size = 12)
        )
    }
  
  scatter.gg <- gridExtra::grid.arrange(scatter1, scatter2, ncol = 1)
  
  output_container <- rbind(
    output_container
  , tibble(
    output = "Histogram of Predictions"
  , data   = NA
  , plot   = hist.gg %>% list()
  )) %>% rbind(
    . 
  , tibble(
    output = "Scatter of Predictions"
  , data   = NA
  , plot   = scatter.gg %>% list()
  ))
  
  return(
    list(
      model_fits     = model_fit_container
    , output_summary = output_container
    )
  )
  
}
