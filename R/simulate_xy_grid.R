#' Simulate three covaraites over an arbitrary x, y grid to test code pipeline with
#' a stronger match between simulated and empirical data
#'
#'
#' @title simulate_xy_grid

#' @param cov_range Min and max of covariates
#' @return Tibble of simulated data with x y coords 
#' @author Morgan Kain
#' @export

simulate_xy_grid <- function(cov_range) {

## Define spatial grid
x_seq <- seq(-10, 10, length.out = 100)
y_seq <- seq(-10, 10, length.out = 100)
grid_df <- expand.grid(x_coord = x_seq, y_coord = y_seq)
coords <- as.matrix(grid_df)
n_locs <- nrow(coords)

# Distance matrix
dist_mat <- rdist(coords)

# Exponential spatial covariance function
spatial_cov <- function(d, range = 3, sill = 1) {
  sill * exp(-d / range)
}

# Create spatial covariance matrix
C_spatial <- spatial_cov(dist_mat)

# Simulate 3 independent spatial fields
sim_x1 <- rmvnorm(1, mean = rep(0, n_locs), sigma = C_spatial)
sim_x2 <- rmvnorm(1, mean = rep(0, n_locs), sigma = C_spatial)
sim_x3 <- rmvnorm(1, mean = rep(0, n_locs), sigma = C_spatial)

# Rescale to [-3, 3]
scale_to_range <- function(x, min_val = cov_range[1], max_val = cov_range[2]) {
  rng <- range(x)
  (x - rng[1]) / (rng[2] - rng[1]) * (max_val - min_val) + min_val
}

sim_df <- grid_df %>%
  mutate(
    x1 = scale_to_range(sim_x1)[1, ],
    x2 = scale_to_range(sim_x2)[1, ],
    x3 = scale_to_range(sim_x3)[1, ]
  )

saveRDS(sim_df, "data/simulated_xygrid.Rds")

return(sim_df)

}
