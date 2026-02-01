#' Build the probability inegral transform histograms for internal model validation
#'
#'
#' @title pit_outcomes

#' @param dat model_data_updated %>% filter(data_type == "test") 
#' @param preds built_cdf_pdf
#' @return Tibble of search grid and other needs for model tuning
#' @author Morgan Kain
#' @export

generate_pit_metric <- function(dat, preds) {
  
  ## Extract cdfs in the test set
  preds <- built_cdf_pdf %>% dplyr::select(cdfs) %>% unnest(cdfs) %>%
    filter(point_id %in% dat$point_id) 
  
  ## If there are any failures remove them
  missids <- dat$point_id[which(dat$point_id %notin% preds$point_id)]
  if (length(missids) > 0) {
    point_ids <- dat$point_id[-dat$point_id[which(dat$point_id %notin% preds$point_id)]]
  } else {
    point_ids <- dat$point_id
  }
  
  ## Build the required data structures
   ## y_grid is just the grid over seroprevalence for whicht he cdf is calculated
  y_grid <- preds %>% filter(point_id == dat$point_id[1]) %>% pull(Prediction) 
  
  ## Build a matrix of cdf estimates for all of the test points
  Fhat <- preds %>% arrange(point_id, Prediction) %>%
    dplyr::select(point_id, Prediction, cdf) %>%
    pivot_wider(names_from = Prediction, values_from = cdf) %>%
    dplyr::select(-point_id) %>% as.matrix()
  
  ## True values
  y_obs  <- dat %>% arrange(point_id) %>% filter(point_id %in% point_ids) %>% pull(y)

  ## Data for prediction
  X_test <- dat %>% arrange(point_id) %>% 
    dplyr::select(-c(point_id, data_type, lon, lat, weights, raw_id, y, block_id))
  
  ## Sample size
  N_test <- dat %>% arrange(point_id) %>% pull(N_as_pred) %>% exp() %>% round()
  
  ## PIT for estimated CDF
  u <- randomized_pit(Fhat, y_grid, y_obs, eps0 = 0)
  
  
  ## Binomial Noise injected Probability Integral Transform ------------------------
  
  ## Monte Carlo draws per test point
  M <- 2000   
  
  ## list of length n_test; each element is numeric vector length M
  y_draws <- vector("list", length = nrow(Fhat))
  
  for (i in seq_len(nrow(Fhat))) {
    
    ## 1) draw latent prevalences
    p_draw <- draw_from_cdf(
      Frow = Fhat[i, ]
    , grid = y_grid
    , M    = M)
    
    ## 2) binomial sampling
    k_draw <- rbinom(
      n    = M
    , size = N_test[i]
    , prob = p_draw)
    
    # 3) observed ratios
    y_draws[[i]] <- k_draw / N_test[i]
  }
  
  u2 <- vapply(seq_along(y_draws), function(i) {
    rand_pit(y_draws[[i]], y_obs[i])
  }, numeric(1))
  
  return(
    tibble(
      PIT   = u %>% list()
    , PIT_b = u2 %>% list()
    )
  )
  
}

  
## Series of helper functions -----------------------------------------------------
  
## returns F(y) with linear interpolation; grid is very fine, so probably would get just about
 ## an identical answer to just round the probability to the nearest 0.001
cdf_at <- function(F_row, y_grid, y) {
 approx(x = y_grid, y = F_row, xout = y, method = "linear", ties = "ordered", rule = 2)$y
}

## Return the smallest y such that F(y) >= tau
q_at <- function(F_row, y_grid, tau) {

  idx <- which(F_row >= tau)[1]
  
  ## Safety but basically not needed
  if (is.na(idx)) return(max(y_grid)) 
  if (idx == 1) return(y_grid[1])
  
  ## linear interpolate between idx-1 and idx. Again, very fine grid so subtration about similar
   ## but better to be thorough 
  y1 <- y_grid[idx - 1]; y2 <- y_grid[idx]
  f1 <- F_row[idx - 1] ;  f2 <- F_row[idx]
  
  if (f2 == f1) return(y2)
  
  return(y1 + (tau - f1) * (y2 - y1) / (f2 - f1))
  
}

## Calculate the PIT, doing a bit of "smudging" at 0 due to collapsing of density at 0 / 0.001 given
 ## how the CDF is generated for the discrete grid
randomized_pit       <- function(Fhat, y_grid, y_obs, eps0 = 0) {
  
  n <- length(y_obs)
  u <- numeric(n)
  
  F0  <- Fhat[, 1]          
  F0m <- rep(eps0, n)     
  
  ## Get the CDF value at each y, doing the runif at 0 for the "smudging" at the border in
   ## probability space [0, ]
  for (i in seq_len(n)) {
    yi <- y_obs[i]
    if (yi <= 0) {
      u[i] <- runif(1, min = F0m[i], max = F0[i])
    } else {
      u[i] <- cdf_at(Fhat[i, ], y_grid, yi)
    }
  }
  
  return(u)
  
}

## If injecting binomial sampling error based on N into the PIT calculation (i.e., to simulate
 ## the process of doing sampling in an area), need to draw values from the cdf
 ## this function does that -- gets the "empirical" CDF with binomial sampling injected noise into the predicted
 ## cdf which we are treating here (if we go this direction) as the "latent" cdf
draw_from_cdf <- function(Frow, grid, M) {
  approx(x = Frow, y = grid, xout = runif(M), rule = 2, ties = "ordered")$y
}

## PIT with the binomial error injected draws 
rand_pit      <- function(draws, y) {
  F_left <- mean(draws <  y)
  F_at   <- mean(draws <= y)
  runif(1, F_left, F_at)
}

