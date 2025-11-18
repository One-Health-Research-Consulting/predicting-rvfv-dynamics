#' For each fitted model calculate variable importance 
#'
#'
#' @title calculate_variable_importance

#' @param fitted_model fitted_models target
#' @param dat model_data_updated target
#' @param num_vars number of variables for partial dependence plots
#' @param
#' @param
#' @return Tibble of variable importance metrics
#' @author Morgan Kain
#' @export

calculate_variable_importance   <- function(fitted_model, dat, num_vars) {
  
  ## Variable Importance
  VIP     <- vip::vip(fitted_model$fitted_model[[1]], num_features = num_vars)
  imp_tbl <- vip::vi(fitted_model$fitted_model[[1]]) %>% dplyr::arrange(., desc(Importance))
  
  ## Prep the data
  if (fitted_model$Method == "rf") {
    prepped_data <- recipes::bake(
      workflows::extract_recipe(fitted_model$full_fitted_workflow[[1]])
    , new_data = dat 
    ) %>% mutate(across(everything(), as.numeric))
    predfun <- function(object, newdata) { predict(object, as.matrix(newdata))[[1]] }
  } else if (fitted_model$Method == "gbm") {
    prepped_data <- recipes::bake(
      workflows::extract_recipe(fitted_model$full_fitted_workflow[[1]])
    , new_data = dat 
    ) %>% dplyr::select(all_of(fitted_model$fitted_model[[1]]$preproc$x_names))
    predfun <- function(object, newdata) { predict(object, as.matrix(newdata)) }
  } else {
    stop("Unknown Method")
  }

  vartt <- imp_tbl[1:num_vars, 1]$Variable
  
  for (i in seq_along(vartt)) {
    p1 <- pdp::partial(
        object          = parsnip::extract_fit_engine(fitted_model$fitted_model[[1]])
      , pred.var        = vartt[i]
      , pred.fun        = predfun
      , grid.resolution = 30
      , ice             = TRUE
      , train           = prepped_data
      , parallel        = FALSE
    ) %>% 
      group_by_at(vartt[i]) %>%
      summarise(yhat = mean(yhat), .groups = "drop") %>%
      rename(value = 1) %>%
      mutate(variable = vartt[i], .before = 1)
    if (i == 1) {
      p1.f <- p1
    } else {
      p1.f <- rbind(p1.f, p1)
    }
    rm(p1); gc()
  }
  
  return(
    tibble(
      top_variables_vip = imp_tbl %>% mutate(
        Method   = fitted_model$Method
      , quantile = fitted_model$quantile
      ) %>% list()
    , pdp_df            = p1.f    %>% mutate(
        Method   = fitted_model$Method
      , quantile = fitted_model$quantile
    ) %>% list()
    )
  )
  
}


#' Across all fitted models, compare variable importance

compare_vi <- function(variable_importance) {
  
  vi.gg <- variable_importance$top_variables_vip %>% 
    do.call("rbind", .) %>% 
    group_by(Variable, Method) %>%
    summarize(
      lwr_imp = quantile(Importance, 0.025)
      , mid_imp = quantile(Importance, 0.500)
      , upr_imp = quantile(Importance, 0.975)
    ) %>%
    arrange(mid_imp) %>% 
    group_by(Method) %>%
    mutate(Variable = factor(Variable, levels = unique(Variable))) %>% {
      ggplot(., aes(mid_imp, Variable)) + 
        geom_point() + 
        geom_errorbarh(aes(xmin = lwr_imp, xmax = upr_imp)) +
        theme(
          axis.text.x = element_text(size = 10)
          , axis.text.y = element_text(size = 10)
          , strip.text.x = element_text(size = 7)
        ) +
        facet_wrap(~Method, scales = "free_x") +
        xlab("Importance Measure") 
    }
  
  rf_imp.gg <-variable_importance$pdp_df %>% 
    do.call("rbind", .) %>% 
    filter(Method == "rf") %>% 
    mutate(value = as.numeric(value)) %>% {
      ggplot(., aes(value, yhat)) + 
        geom_line(aes(colour = as.factor(quantile))) + 
        theme(
          axis.text.x = element_text(size = 10)
          , axis.text.y = element_text(size = 10)
          , strip.text.x = element_text(size = 7)
        ) +
        facet_wrap(~variable, scales = "free")
    }
  
  gbm_imp.gg <- variable_importance$pdp_df %>% 
    do.call("rbind", .) %>% 
    filter(Method == "gbm") %>% 
    mutate(value = as.numeric(value)) %>% {
      ggplot(., aes(value, yhat)) + 
        geom_line(aes(colour = as.factor(quantile))) + 
        theme(
          axis.text.x = element_text(size = 10)
          , axis.text.y = element_text(size = 10)
          , strip.text.x = element_text(size = 7)
        ) +
        facet_wrap(~variable, scales = "free")
    }
  
  return(
    tibble(
      vi_gg      = vi.gg      %>% list()
    , pdp_rf_gg  = rf_imp.gg  %>% list()
    , pdp_gbm_gg = gbm_imp.gg %>% list()
    )
  )
  
}
