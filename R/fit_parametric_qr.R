#' Fit parametric quantile regression to serve as a comparison
#'
#'
#' @title fit_parametric_qr

#' @param dat Either simulated or empirical data. Tibble of three columns (see output from simulate_example_data)
#' @param target_quantile Non-dynamically two of the many quantiles fit in the machine learning pipeline
#' @param make_plot if TRUE make a plot. Currently written to be non-dynamic and really only works for simple data sim with x1, x2, and x3
#' @return Tibble of model fit and summary plot
#' @author Morgan Kain
#' @export

fit_parametric_qr <- function(dat, target_quantile, make_plot) {
  
  quantile_names <- paste("Q", paste(target_quantile*100, "%", sep = ""), sep = "")
  
  #### Fit quantile regression (parametric) on transformed data -------------------
  tdat <- dat$data_for_fitting[[1]] %>% 
    dplyr::select(-c(point_id, x, y_prop, pres_pred, epi_pred
                     , extra_pred, has_rift, epi_p, epi, active_epi))
  
  tdat_formula <- paste(
    "y ~ "
  , paste(names(tdat %>% dplyr::select(-n, -y)), collapse = " + ")
  , sep = ""
  ) %>% as.formula()
  
  model.m <- rq(tdat_formula
    , data    = tdat
    , tau     = target_quantile[1]
    , weights = n)
  
  model.u <- rq(tdat_formula
    , data    = tdat
    , tau     = target_quantile[2]
    , weights = n)
  
  if (make_plot) {
  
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
  
  pgg1 <- dat$summary_plot[[1]] + 
    geom_line(data = predvals.m, aes(x1, predvals)) +
    geom_line(data = predvals.u, aes(x1, predvals), colour = "firebrick3")
  
  storage_tibble <- tibble(
      model     = "Parametric"
    , what      = "model fit"
    , quantile  = quantile_names
    , output    = list(predvals.m, predvals.u)
    ) %>% rbind(
      .
    , tibble(
      model     = "Parametric"
    , what      = "plot"
    , quantile  = paste(quantile_names, collapse = " - ")
    , output    = pgg1 %>% list()
    ))
  
  } else {
    
    x1_range <- seq(-2, 3, by = 0.1)
    
    predvals.m <- tdat %>% 
      mutate(
        predvals_raw = predict(model.m)
      , predvals = plogis(predvals_raw)
      )
    
    predvals.u <- tdat %>% 
      mutate(
        predvals_raw = predict(model.u)
      , predvals = plogis(predvals_raw)
      )
    
  storage_tibble <- tibble(
      model     = "Parametric"
    , what      = "model fit"
    , quantile  = quantile_names
    , output    = list(predvals.m, predvals.u)
    ) %>% rbind(
      .
    , tibble(
      model     = "Parametric"
    , what      = "plot"
    , quantile  = paste(quantile_names, collapse = " - ")
    , output    = NA
    ))
    
  }

  return(storage_tibble)
  
}

