#' Calibrate the cdf fitting parameters on the folds using the optimal hyperparameter set for pinball loss
#'
#'
#' @title generate_fold_level_predictions

#' @param
#' @return Tibble of quantile predictions across all training data
#' @author Morgan Kain
#' @export

generate_fold_level_predictions <- function(folds.t, workfl, lambda_selected, use_lat_lon, fitting_scale, hypergrid_id, outpath, overwrite) {

  ## Set filenames
  save_filename <- paste(
    outpath
  , "/"
  , "bootid_"
  , folds.t$bootid
  , "_foldid_"
  , folds.t$id
  , ".parquet"
  , sep = "")
  
  ## Check if saved file exists and not overwrite
  if (file.exists(save_filename) && !overwrite) {
    message("file already exists and can be loaded, skipping processing")
    return(save_filename)
  }
  
  workflow.t  <- workfl[[1]]
  best_set.t <- folds.t$pars[[1]]

## Fit model to the given fold for all quantiles
all_preds <-  purrr::map(seq_len(nrow(best_set.t)), .f = function(i) {

   best_pars.t   <- best_set.t$params[[i]]
   quantile.t    <- best_set.t$quantile[i]
   quantile_name <- paste("Q", paste(quantile.t * 100, "%", sep = ""), sep = "")

   ## Update the workflow with the best set of hyperparameters
   model <- workflow.t |>
     extract_spec_parsnip() |>
     finalize_model(best_pars.t)

   workflow.t <- workflow.t |> update_model(model)

   ## Use the entire training dataset to fit the model before testing on holdout data
   final_rf_fit <- workflow.t |> fit(data = analysis(folds.t$splits[[1]]))

   ## Extract model fit out of the parsnip ecosystem for making predictions
   rf_extracted_fit <- extract_fit_parsnip(final_rf_fit)

   ## Prepare to predict on the new data with the model recipe extracted from the
   ## full model fitted workflow
   rec_prep <- extract_recipe(final_rf_fit)
   x_new    <- bake(rec_prep, new_data = assessment(folds.t$splits[[1]]))

   ## Get the ranger engine
   eng <- extract_fit_engine(rf_extracted_fit)

   ## Call ranger directly for quantiles
   pred_q <- predict(
      eng
    , data      = x_new
    , type      = "quantiles"
    , quantiles = quantile.t)

   pred_tibble_rf        <- as_tibble(pred_q$predictions)
   names(pred_tibble_rf) <- quantile_name

   rf_pred <- cbind(assessment(folds.t$splits[[1]]), pred_tibble_rf) |>
     mutate(Method = "rf", .before = 1) |>
     pivot_longer(
       contains("%")
       , names_to  = "Quantile"
       , values_to = "Prediction"
     ) |>
     relocate(Quantile, Prediction, .after = y)

   rf_pred |> mutate(foldid = folds.t$id, bootid = folds.t$bootid, .before = Quantile)

  }) |>
  bind_rows()

all_preds <- all_preds |>
  arrange(bootid, raw_id, Quantile) |>
  group_by(raw_id, Quantile) |>
  mutate(raw_id_rep = seq_len(n()), .after = raw_id) |>
  rowwise() |>
  mutate(raw_id_new = paste(raw_id, raw_id_rep, sep = "-"), .after = raw_id_rep) |>
  relocate(point_id, .after = raw_id_new)

write_parquet(all_preds, save_filename, compression = "gzip", compression_level = 5)

save_filename

}


#' @title calibrate_cdf_parameters

#' @param
#' @return loss for each cdf parameter set
#' @author Morgan Kain
#' @export

calibrate_cdf_parameters <- function(preds, cdf_params, fitting_scale, nbins, uni_point_id_name, outpath, overwrite) {

  cdf_params.t <- cdf_params[[1]]
  preds        <- preds[[1]]
  
  ## Set filenames
  save_filename <- paste(
    outpath
    , "/"
    , "bootid_"
    , unique(preds$bootid)
    , "_cdf_pars_chunk_"
    , unique(cdf_params.t$chunk_up)
    , ".parquet"
    , sep = "")
  
  ## Check if saved file exists and not overwrite
  if (file.exists(save_filename) && !overwrite) {
    message("file already exists and can be loaded, skipping processing")
    return(save_filename)
  }
  
  all.u <- purrr::map(seq_len(nrow(cdf_params.t)), .f = function(i) {

    ## Build the cdfs
    built_cdfs <- build_cdf_pdf(
        preds             = tibble(chunk = preds |> list())
      , fitting_scale     = fitting_scale
      , smooth_zeros      = cdf_params.t[i, ]$smooth_zeros
      , smoothness_adjust = cdf_params.t[i, ]$smoothness_adjust
      , sero_at_zero      = cdf_params.t[i, ]$sero_at_zero
      , second_sero       = cdf_params.t[i, ]$second_sero
      , start_k           = cdf_params.t[i, ]$start_k
      , uni_point_id_name = uni_point_id_name
      , debugging         = FALSE)

    ## Set up and calculate PIT

    ## Extract cdfs in the test set
    built_cdfs <- built_cdfs |> dplyr::select(cdfs) |> unnest(cdfs)

    ## If there are any cdf failures remove them
    built_cdfs <- built_cdfs |>
      rowwise() |>
      mutate(raw_id_check = strsplit(raw_id_new, "-")[[1]][1], .after = raw_id_new) |>
      ungroup() |>
      mutate(raw_id_check = as.numeric(raw_id_check))

    succ_ids    <- unique(built_cdfs$raw_id_check)

      missids   <- unique(preds$raw_id)[which(unique(preds$raw_id) %notin% succ_ids)]
    if (length(missids) > 0) {
      point_ids <- unique(preds$raw_id)[-(which(unique(preds$raw_id) %notin% succ_ids))]
    } else {
      point_ids <- succ_ids
    }

    ## Build the required data structures
    ## y_grid is just the grid over seroprevalence for which the cdf is calculated
    y_grid <- built_cdfs |> filter(!!sym(uni_point_id_name) == unique(get(uni_point_id_name))[1]) |> pull(Prediction)

    ## First step to build a matrix of cdf estimates for all of the test points
    Fhat <- built_cdfs |>
      arrange(raw_id_check, get(uni_point_id_name), Prediction) |>
      dplyr::select(raw_id_check, !!uni_point_id_name, Prediction, cdf)

    ## Mapping of the two point ids
    needed_raw_y <- Fhat |>
      group_by(get(uni_point_id_name)) |>
      dplyr::slice(1) |>
      arrange(raw_id_check) |>
      pull(raw_id_check)

    Fhat <- Fhat |>
     dplyr::select(-c(raw_id_check)) |>
     pivot_wider(names_from = Prediction, values_from = cdf)

    ## True values
    y_obs  <- preds |>
      arrange(raw_id) |>
      group_by(raw_id) |>
      dplyr::slice(1) |>
      filter(raw_id %in% needed_raw_y) |>
      dplyr::select(raw_id, y) |>
      right_join(data.frame(raw_id = needed_raw_y)) |>
      pull(y)

    Fhat <- Fhat |> dplyr::select(-!!uni_point_id_name) |> as.matrix()

    ## PIT for estimated CDF
    u   <- randomized_pit_grid(Fhat, y_grid, y_obs)
    u.m <- pit_uniformity_loss(u, nbins = nbins)
    rownames(u.m) <- NULL

    ## Calculate the loss metrics
    rownames(cdf_params.t) <- NULL
    oout                   <- u.m |> cbind(cdf_params.t[i, ])
    rownames(oout)         <- NULL
    oout

  }) |>
  bind_rows()

  all.u <- all.u |> mutate(bootid = unique(preds$bootid), .before = 1)

  write_parquet(all.u, save_filename, compression = "gzip", compression_level = 5)
  
  save_filename

}


#' @title pit_uniformity_loss

#' @param
#' @return difference from uniform for a few different methods and penalties
#' @author Morgan Kain
#' @export

pit_uniformity_loss      <- function(u, nbins, w_penalty = 0.25) {

  n <- length(u)

  ## Cramér–von Mises statistic for Uniform(0,1)
   ## W^2 = 1/(12n) + sum_i (u_(i) - (2i-1)/(2n))^2
  us <- sort(u)
  i  <- seq_len(n)
  W2 <- 1 / (12 * n) + sum((us - (2 * i - 1) / (2 * n))^2)
  base_loss1 <- W2

  ## Anderson–Darling for Uniform(0,1): emphasizes tails
  us <- sort(u)
  i  <- seq_len(n)
  AD <- -n - mean((2 * i - 1) * (log(us) + log(1 - rev(us))))
  base_loss2 <- AD

  ## Energy distance between U and Uniform(0,1) in 1D
  us   <- sort(u)
  e_uu <- (2 / n^2) * sum((2 * seq_len(n) - n - 1) * us)
  e_uv <- mean(us^2 / 2 + (1 - us)^2 / 2)
  base_loss3 <- e_uv - 0.5 * e_uu - 0.5 * (1 / 3)


  ## Penalty from PIT shape
   ## Idea: for calibrated forecasts, PIT is uniform => mean=0.5, var=1/12, skew=0, kurtosis=1.8 (excess=-1.2)
   ## Over-dispersed forecasts tend to create PIT mound near 0.5 (low variance),
   ## under-dispersed tends to create U-shape (high variance).
  pen <- 0

  ## Moment-based penalization
  m     <- mean(u)
  v     <- var(u)
  v0    <- 1 / 12
  ## fourth central moment-based kurtosis (robust-ish with n>=50)
  mu4   <- mean((u - m)^4)
  kurt  <- mu4 / (v^2 + 1e-18)  # avoid divide by 0
  kurt0 <- 1.8

  ## penalize deviation in mean, variance, and kurtosis from uniform targets
   ## (weights chosen to be comparable scale; tweak w_penalty if needed)
  pen1 <- (m - 0.5)^2 + (v - v0)^2 + 0.1 * (kurt - kurt0)^2

  ## Entropy
   ## Histogram entropy: uniform PIT maximizes entropy.
   ## Penalize low entropy (e.g., overly concentrated around 0.5 or extremes).
  h    <- hist(u, breaks = nbins, plot = FALSE)$density
  p    <- h / sum(h)
  p    <- p[p > 0]
  H    <- -sum(p * log(p))
  Hmax <- log(nbins)
  pen2 <- (Hmax - H)  # 0 when uniform, positive otherwise

  ## Return all options for eventually taking a mixture or rank based approach for finding the best set
  data.frame(
    method  = rep(c("cvm", "ad", "energy"), 2)
  , penalty = rep(c("moment", "entropy"), each = 3)
  , loss = c(base_loss1 + w_penalty * pen1
  , base_loss2 + w_penalty * pen1
  , base_loss3 + w_penalty * pen1
  , base_loss1 + w_penalty * pen2
  , base_loss2 + w_penalty * pen2
  , base_loss3 + w_penalty * pen2
    )
  )

}
