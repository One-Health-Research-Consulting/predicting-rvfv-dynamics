#' Simulate Example Data Alt. Alternative more general function to simulate seroprevalence
#' values using an arbitrary number of covariates. Designed to take in the covariates on top
#' of the gridded map of Africa built in the openrvfcast repo
#' 
#'
#' @title simulate_example_data_alt

#' @param n_total Total sample size (i.e., number of seroprevalence studies)
#' @param n_per Sample size per seroprevalence study
#' @param rift_prev Overall rate of places that generally dont have rift
#' @param eff_size_range Effect size min and max for the covariates on group membership.
#' @param prop_in_epi Proportion of serological studies on epidemic class conducted during an epidemic
#' @param beta_dist_coefs matrix of, for now, 8 coefficients for three beta distributions that control Seroprevalence values for the three regimes
#' (generally no rift, epidemic, endemic). 2 beta distribution parameters for first, 4 for second, 2 for third 
#' @param extra_effect_epi Additional effect size covariates have on seroprevalence during an epidemic
#' @param target_quantile What quantile to fit to
#' @param has_rift_bump upwards adjustment to the linear predictor for has rift or not on the logit scale to adjust more places to having rift
#' @param xy_coords_file Path to saved grid of x y coordinates and covariate data
#' @return Tibble of data and some summary plots of the data
#' @author Morgan Kain
#' @export

simulate_example_data_alt <- function(
      n_total, n_per, rift_prev, eff_size_range
    , prop_in_epi, beta_dist_coefs
    , extra_effect_epi, target_quantile, cov_range
    , has_rift_bump, xy_coords_file
) {
  
  ## Tibble home for output
  sim_data_container <- tibble(
      simulated_data   = NA
    , sero_summary     = NA
    , summary_plot     = NA
    , eff_sizes        = NA
    , xy_coords        = NA
  )
  
  #### First simulate (or load a previously simulated) x, y grid of three covariates ------
  if (class(xy_coords_file)[1] == "character") {
  if (file.exists(xy_coords_file)) {
    cov_vals <- readRDS(xy_coords_file) %>% mutate(point_id = seq(n()), .before = 1) %>% 
      dplyr::select(-index) %>% 
      rename(x_coord = x, y_coord = y)
  } else {
    cov_vals <- simulate_xy_grid(cov_range)
  }
  } else {
    cov_vals <- xy_coords_file %>% mutate(point_id = seq(n()), .before = 1) %>% 
      dplyr::select(-index) %>% 
      rename(x_coord = x, y_coord = y)
  }
  
  ## sample n data points from this grid
  vals <- sample(cov_vals$point_id, n_total)
  
  #### Simulate Data ---------------------------------------------------------------
  sim_data  <- simulate_sero_vals(
    cov_vals         = cov_vals
  , n_per            = n_per
  , extra_effect_epi = extra_effect_epi
  , prop_in_epi      = prop_in_epi
  , eff_size_range   = eff_size_range
  , has_rift_bump    = 2
  , vals             = vals
  , beta_dist_coefs  = beta_dist_coefs
  , custom_eff_sizes = TRUE
  )
  
  sim_data_container$sero_summary <- sim_data$sim_data[[1]] %>% 
    group_by(epi) %>% 
    summarize(
      tq  = quantile(y_prop, target_quantile)
    , med = median(y_prop)
    ) %>% list()
  
  random_var <- names(cov_vals[10])
  
  sim_data.s <- sim_data$sim_data[[1]] %>% 
    mutate(x1_r = round(get(random_var), 1)) %>%
    group_by(x1_r) %>%
    summarize(mid = median(y_prop))
  
  sim_data_container$summary_plot <- sim_data$sim_data[[1]] %>% 
    mutate(upr_quant = ifelse(y_prop > quantile(y_prop, 0.8), 1, 0) %>% as.factor()) %>% {
      ggplot(., aes(x1, y_prop)) + 
        geom_point(aes(colour = upr_quant)) +
        geom_line(data = sim_data.s, aes(x1_r, mid)) + 
        scale_colour_brewer(palette = "Dark2", name = "> 80%") +
        theme(legend.position = "none") +
        xlab("Scaled Covariate") +
        ylab("Seroprevalence")
    } %>% list()
  
  cov_vals %<>% mutate(n = 100, y = NA)
  
  sim_data_container$simulated_data <- sim_data$sim_data 
  sim_data_container$xy_coords      <- cov_vals %>% list()
  sim_data_container$eff_sizes      <- sim_data$eff_sizes
  
  return(sim_data_container)
  
}

## Internal function that does the simulation of the seroprevalence values based on
## an arbitrary number of covariates
simulate_sero_vals <- function(cov_vals, n_per, extra_effect_epi
                               , prop_in_epi, eff_size_range
                               , has_rift_bump, vals
                               , beta_dist_coefs
                               , custom_eff_sizes) {
  
  eff_sizes <- tibble(
    covariate = names(cov_vals)[-c(1:3)]
    ## non-dynamic can fix later 
  , type      = sapply(cov_vals, class)[-c(1:3)]
    ) %>%
    rowwise() %>%
    mutate(levels = ifelse(type == "numeric", 1, n_distinct(cov_vals %>% pull(covariate)))) %>%
    mutate(eff_sizes = c(runif(levels, eff_size_range[1], eff_size_range[2])) %>% list()) %>%
    ## pick some covariates to affect rift prevalence and some covariates to affect 
     ## being in an epidemic or endemic regime
    mutate(impact = sample(c("pres", "epi"), 1)) %>%
    ungroup()
  
  ## Do some manual adjusting for an example for slides for TAZ
  if (custom_eff_sizes) {
    eff_sizes$impact           <- c(c("pres"), rep("epi", 19), rep("pres", 14))
    eff_sizes$eff_sizes[1]     <- c(-2, 1, 1, 2, 1, -1, 1, -1, 2) %>% list()
    eff_sizes$eff_sizes[2:20]  <- runif(19, -1, 1) %>% as.list()
    eff_sizes$eff_sizes[13]    <- 2 %>% list()
    eff_sizes$eff_sizes[7]     <- -2 %>% list()
    eff_sizes$eff_sizes[21:24] <- c(-2, 2, 2, 2) %>% as.list()
    eff_sizes$eff_sizes[25]    <- runif(5) %>% list()
    eff_sizes$eff_sizes[26]    <- runif(8) %>% list()
    eff_sizes$eff_sizes[27:34] <- runif(8, -1, 1) %>% as.list()
    eff_sizes$eff_sizes[33]    <- 2 %>% list()
  }
  
  eff_sizes.p <- eff_sizes %>% filter(impact == "pres")
  eff_sizes.e <- eff_sizes %>% filter(impact == "epi")
  
  sim_data  <- cov_vals %>%
    filter(point_id %in% vals) %>%
    mutate(n = n_per, .before = 1) %>%
    mutate(
    , pres_pred  = 0
    , epi_pred   = 0
    , extra_pred = 0
    )
  
  ## RATHER ugly way to do this, but don't want to spend more time on this atm, this
   ## is what my brain could dump out quickly
  for (i in 1:nrow(sim_data)) {
    onerow  <- sim_data[i, ] %>% dplyr::select(-c(x_coord, y_coord, n, point_id))
    
    pres_pred <- c()
    
   for (k in 1:nrow(eff_sizes.p)) {
     if (eff_sizes.p[k, ]$type == "numeric") {
      pres_pred <- c(pres_pred, eff_sizes.p[k, ]$eff_sizes[[1]] * (onerow %>% pull(eff_sizes.p[k, ]$covariate)))
   } else {
      pres_pred <- c(pres_pred, eff_sizes.p[k, ]$eff_sizes[[1]][(onerow %>% pull(eff_sizes.p[k, ]$covariate)) %>% as.integer()])
   }
   }
    
  epi_pred  <- c()
  
  for (k in 1:nrow(eff_sizes.e)) {
    if (eff_sizes.e[k, ]$type == "numeric") {
      epi_pred <- c(epi_pred, eff_sizes.e[k, ]$eff_sizes[[1]] * (onerow %>% pull(eff_sizes.e[k, ]$covariate)))
  } else {
      epi_pred <- c(epi_pred, eff_sizes.e[k, ]$eff_sizes[[1]][(onerow %>% pull(eff_sizes.e[k, ]$covariate)) %>% as.integer()])
  }
    extra_pred <- epi_pred * runif(length(epi_pred), extra_effect_epi[1], extra_effect_epi[2])
  }
  
  sim_data[i, ]$pres_pred  <- plogis(sum(pres_pred) + has_rift_bump)
  sim_data[i, ]$epi_pred   <- plogis(sum(epi_pred))
  sim_data[i, ]$extra_pred <- sum(extra_pred)
}
  
  sim_data %<>% 
    mutate(
      has_rift   = rbinom(n(), 1, pres_pred) # rift_prev
    , epi_p      = plogis(epi_pred)
    , epi        = rbinom(n(), 1, has_rift * epi_p)
    , active_epi = rbinom(n(), 1, has_rift * epi * prop_in_epi)
    ) %>%
    rowwise() %>%
    mutate(
      y = ifelse(
        !has_rift ## 1
        , rbeta(1
                , beta_dist_coefs %>% filter(regime == "little rvf") %>% pull(beta1)
                , beta_dist_coefs %>% filter(regime == "little rvf") %>% pull(beta2)) 
        #, 0
        ## 1 yes (no rift)
        , ifelse( ## 1 no (has rift)
          epi == 1 ## 2
          , ifelse(  ## 2 yes (has epidemics)
            active_epi == 1 ## 3
            , rbeta(1
                    , beta_dist_coefs %>% filter(regime == "epidemic") %>% pull(beta1)
                    , beta_dist_coefs %>% filter(regime == "epidemic") %>% pull(beta2)
            ) ## 3 yes (in epidemic)
            , rbeta(1
                    , beta_dist_coefs %>% filter(regime == "EIP") %>% pull(beta1)
                    , beta_dist_coefs %>% filter(regime == "EIP") %>% pull(beta2)
            )) ## 3 no (out of epidemic)
          , rbeta(1
                  , beta_dist_coefs %>% filter(regime == "endemic") %>% pull(beta1)
                  , beta_dist_coefs %>% filter(regime == "endemic") %>% pull(beta2)
          ) ## 2 no (is endemic)
        ) 
      )
    ) %>%
    ungroup() %>%
    rename(y_prop = y) %>%
    mutate(y = qlogis(y_prop)) %>%
    mutate(
      y      = qlogis(y_prop) + extra_pred * active_epi
    , y_prop = plogis(y)
    )
  
  return(
    tibble(
      sim_data  = sim_data %>% list()
    , eff_sizes = eff_sizes %>% list()
    )
  )
  
}
