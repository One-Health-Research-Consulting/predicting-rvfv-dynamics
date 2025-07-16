#' Simulate Example Data. Data simulator for seroprevalence data to aid some 
#' exploration of alternative machine learning methods for quantile regression 
#' 
#'
#' @title simulate_example_data

#' @param n_total Total sample size (i.e., number of seroprevalence studies)
#' @param n_per Sample size per seroprevalence study
#' @param rift_prev Overall rate of places that generally dont have rift
#' @param eff_size Effect size for the covariates on group membership. Three for now (could consider making more dynamic in the future)
#' @param prop_in_epi Proportion of serological studies on epidemic class conducted during an epidemic
#' @param beta_dist_coefs matrix of, for now, 8 coefficients for three beta distributions that control Seroprevalence values for the three regimes
#' (generally no rift, epidemic, endemic). 2 beta distribution parameters for first, 4 for second, 2 for third 
#' @param extra_effect_x1 Additional effect size x1 has on seroprevalence during an epidemic
#' @param target_quantile What quantile to fit to
#' @param cov_range Range of covariates if xy grid with covariates is simulated. For now all assumed to have same range
#' @param xy_coords_file Path to saved grid of x y coordinates and covariate data
#' @return Tibble of data and some summary plots of the data
#' @author Morgan Kain
#' @export

simulate_example_data <- function(
    n_total, n_per, rift_prev, eff_size, prop_in_epi, beta_dist_coefs
  , extra_effect_x1, target_quantile, cov_range
  , xy_coords_file
) {
  
  ## Tibble home for output
  sim_data_container <- tibble(
    simulated_data   = NA
  , sero_summary     = NA
  , summary_plot     = NA
  , xy_coords        = NA
  , xy_chunked       = NA
  )
  
  #### First simulate (or load a previously simulated) x, y grid of three covariates ------
  if (file.exists(xy_coords_file)) {
    cov_vals <- readRDS(xy_coords_file) %>% mutate(point_id = seq(n()), .before = 1) 
  } else {
    cov_vals <- simulate_xy_grid(cov_range)
  }
  
  ## sample n data points from this grid
  vals <- sample(cov_vals$point_id, n_total)
  
  #### Simulate Data ---------------------------------------------------------------
  sim_data  <- cov_vals %>%
    filter(point_id %in% vals) %>%
    mutate(n = n_per, .before = 1) %>% 
    mutate(
      linpred    = x1 * eff_size[1] + x3 * eff_size[3]
    , has_rift   = rbinom(n(), 1, (x2 * eff_size[2] + 2) %>% plogis()) # rift_prev
    , epi_p      = plogis(linpred)
    , epi        = rbinom(n(), 1, has_rift * epi_p)
    , active_epi = rbinom(n(), 1, has_rift * epi * prop_in_epi)
    ) %>%
    mutate(index = seq(n())) %>%
    group_by(index) %>%
    mutate(
      y = ifelse(
            !has_rift ## 1
          , rbeta(1
                  , beta_dist_coefs %>% filter(regime == "little rvf") %>% pull(beta1)
                  , beta_dist_coefs %>% filter(regime == "little rvf") %>% pull(beta2)
                  ) ## 1 yes (no rift)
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
    dplyr::select(-index) %>%
    rename(y_prop = y) %>%
    mutate(y = qlogis(y_prop)) %>%
    mutate(
      y      = qlogis(y_prop) + x1 * extra_effect_x1 * active_epi
    , y_prop = plogis(y)
    )
  
  sim_data_container$sero_summary <- sim_data %>% 
    group_by(epi) %>% 
    summarize(
      tq  = quantile(y_prop, target_quantile)
    , med = median(y_prop)
    ) %>% list()
  
  sim_data.s <- sim_data %>% 
    mutate(x1_r = round(x1, 1)) %>%
    group_by(x1_r) %>%
    summarize(mid = median(y_prop))
  
  sim_data_container$summary_plot <- sim_data %>% 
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
  
  sim_data_container$simulated_data <- sim_data %>% list()
  sim_data_container$xy_coords      <- cov_vals %>% list()
  
  ## For memory considerations given the expected large number of pixels for the real problem
   ## chunk this up for smaller jobs for making predictions downstream
  xy_coords.chunked <- cov_vals %>% 
    mutate(index = seq(n())) %>%
    mutate(chunk_up = floor(index / 50) + 1) %>% 
    split_tibble(., "chunk_up") %>% tibble() %>% 
    rename(chunk = 1)
  
  sim_data_container$xy_chunked <- xy_coords.chunked %>% list()
  
 return(sim_data_container)
  
}

