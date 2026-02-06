#' Get a weightings vector for the full out of sample set data set for the factor Species
#'
#' @title compute_species_weights_knn

#' @param obs_df
#' @param pred_df
#' @param species_col
#' @param lon
#' @param lat
#' @param k kNN + kernel
#' @param h_km
#' @param study_id_col e.g., "study_id" to equalize studies
#' @param n_weight_col e.g., "N" if you want sample-size influence
#' @param n_weight_power  e.g., 0 => ignore N; 0.5 => sqrt(N); 1 => N
#' @param tau shrinkage to global mix
#' @param chunk_size processing choice to not do everything at once
#' @param crs_out EPSG:6933 (World Equidistant Cylindrical / Equal-area) is fine for this purpose
#' 
#' @return Tibble of predictions for each holdout data point across all quantiles
#' @author Morgan Kain
#' @export

compute_species_weights_knn <- function(
    obs_df
  , pred_df
  , species_col
  , lon
  , lat
  , k              = 200
  , h_km           = 400
  , study_id_col   = NULL
  , n_weight_col   = "N"
  , n_weight_power = 0.5
  , tau            = 5.0
  , chunk_size     = 20000
  , crs_out        = 6933
) {
  
  obs_dt  <- data.table::as.data.table(obs_df)
  pred_dt <- data.table::as.data.table(pred_df)
  
  ## Ensure species is factor with consistent levels
  obs_dt[, (species_col) := as.factor(get(species_col))]
  sp_levels <- levels(obs_dt[[species_col]])
  S         <- length(sp_levels)
  
  ## Project to meters
  obs_dt  <- data.table::as.data.table(to_xy_m(obs_dt,  lon = lon, lat = lat, crs_out = crs_out))
  pred_dt <- data.table::as.data.table(to_xy_m(pred_dt, lon = lon, lat = lat, crs_out = crs_out))
  
  obs_xy  <- as.matrix(obs_dt[, .(x_m, y_m)])
  pred_xy <- as.matrix(pred_dt[, .(x_m, y_m)])
  
  ## Base weights ω_i
  w_base  <- rep(1, nrow(obs_dt))
  
  ## Study balancing: give each study total weight 1 (so each row gets 1/n_study_rows)
  if (!is.null(study_id_col)) {
    sid    <- obs_dt[[study_id_col]]
    tab    <- table(sid)
    w_base <- w_base / as.numeric(tab[as.character(sid)])
  }
  
  ## Optional sample-size weight: multiply by N^power
  if (!is.null(n_weight_col) && n_weight_power != 0) {
    Nvec   <- as.numeric(obs_dt[[n_weight_col]])
    w_base <- w_base * (pmax(Nvec, 1e-12) ^ n_weight_power)
  }
  
  ## Global species mix using base weights (so it matches your weighting scheme)
  sp_id           <- as.integer(obs_dt[[species_col]])
  w_global_raw    <- tapply(w_base, sp_id, sum)
  w_global        <- w_global_raw / sum(w_global_raw)
  w_global        <- as.numeric(w_global)
  names(w_global) <- sp_levels
  
  ## Storage for output weights
  n_pred <- nrow(pred_dt)
  W_out  <- matrix(NA_real_, nrow = n_pred, ncol = S, dimnames = list(NULL, sp_levels))
  W_mass <- numeric(n_pred)
  
  ## Chunked kNN search
  n_chunks <- ceiling(n_pred / chunk_size)
  message("Computing kNN weights in ", n_chunks, " chunks...")
  
  for (cc in seq_len(n_chunks)) {
   
    i1  <- (cc - 1) * chunk_size + 1
    i2  <- min(cc * chunk_size, n_pred)
    idx <- i1:i2
    
    nn        <- RANN::nn2(data = obs_xy, query = pred_xy[idx, , drop = FALSE], k = min(k, nrow(obs_xy)))
    nn_idx    <- nn$nn.idx
    nn_dist_m <- nn$nn.dists
    d_km      <- nn_dist_m / 1000
    
    ## Kernel weights K(d/h) * base weights
    K    <- gaussian_kernel(d_km, h_km = h_km) # matrix [chunk_n x k]
    wb   <- matrix(w_base[nn_idx], nrow = nrow(nn_idx), ncol = ncol(nn_idx))
    w_ik <- K * wb
    
    ## Total mass for shrinkage
    Wm          <- rowSums(w_ik)
    W_mass[idx] <- Wm
    
    ## Species-weighted sums
     ## Build species indicator via integer codes at neighbor indices
    sp_nn <- matrix(sp_id[nn_idx], nrow = nrow(nn_idx), ncol = ncol(nn_idx))
    
    ## Accumulate per species efficiently
     ## For each row r, sum w_ik[r, ] into bins sp_nn[r, ]
    W_local <- matrix(0, nrow = length(idx), ncol = S)
    for (s in seq_len(S)) { W_local[, s] <- rowSums(w_ik * (sp_nn == s)) }
    
    ## Normalize to local proportions (handle zero mass)
    denom         <- rowSums(W_local)
    ## if denom==0 (extremely unlikely with kNN), fall back to global
    W_prop        <- W_local
    ok            <- denom > 0
    W_prop[ok, ]  <- W_local[ok, , drop = FALSE] / denom[ok]
    W_prop[!ok, ] <- rep(w_global, each = sum(!ok))
    
    ## Shrink toward global when local mass is small
    a        <- shrink_alpha(Wm, tau = tau)  # length chunk
    W_shrunk <- W_prop
    for (s in seq_len(S)) { W_shrunk[, s] <- (1 - a) * W_prop[, s] + a * w_global[s] }
    
    ## Normalize again (numerical safety)
    W_shrunk     <- W_shrunk / rowSums(W_shrunk)
    W_out[idx, ] <- W_shrunk
    
    if (cc %% 5 == 0 || cc == n_chunks) { message("  chunk ", cc, "/", n_chunks, " done (rows ", i1, "-", i2, ")") }
    
  }
  
  list(
    W = W_out
  , global_mix = w_global
  , mass = W_mass
  , species_levels = sp_levels
  )
  
}


### Helper functions --------------------------------------------------------------

to_xy_m         <- function(df, lon = "lon", lat = "lat", crs_out = 6933) {
  sf_obj <- sf::st_as_sf(df, coords = c(lon, lat), crs = 4326, remove = FALSE)
  sf_obj <- sf::st_transform(sf_obj, crs_out)
  xy     <- sf::st_coordinates(sf_obj)
  
  cbind(df, x_m = xy[,1], y_m = xy[,2])
}

gaussian_kernel <- function(d_km, h_km) exp(-0.5 * (d_km / h_km)^2)

## shrinkage weight alpha = tau / (tau + W_mass)
 ## tau is on the same "scale" as the kernel mass; higher tau => more shrinkage to global mix
shrink_alpha    <- function(W_mass, tau) tau / (tau + W_mass)

