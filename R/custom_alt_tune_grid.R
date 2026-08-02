#' Evaluate the model for a given set of hyperparameters and CV fold. This pulls
#' out the key pieces of tune::tune_grid while allowing for targets integration
#'
#'
#' @title custom_alt_tune_grid

#' @param tuning.t Workflows for a given Method across quantiles
#' @param folds.t CV fold
#' @param grid.t hyperparameter set
#' @param round fine or coarse, hyperparameter selection proceeds a bit differently depending on the choice
#' @param fitting_scale identifier to classify fit -- what scale was used in fitting
#' @param use_lat_lon identifier to classify fit -- was lat and lon used as covariates
#' @param lambdas
#' @param hypergrid_id identifier for the hyper set that was used
#' @param fitting_focus whether fitting to non-humans or humans
#' @param outpath where to save files
#' @param overwrite boolean to decide if to write over a previously saved output
#' @return Tibble of loss |
#' @author Morgan Kain
#' @export

custom_alt_tune_grid <- function(tuning.t, folds.t, grid.t, round, fitting_scale, use_lat_lon, lambdas, hypergrid_id, fitting_focus, outpath, overwrite) {

  workflow.t <- tuning.t$workflow[[1]]

  if (round == "coarse") {
    quantile.t <- tuning.t$quantile[[1]]
    fitname     <- names(grid.t)
    grid.t     <- grid.t[[1]] |> dplyr::select(-chunk_up)
    ## Possible lambdas
    lambda_vec <- lambdas
  } else if (round == "fine") {
    grid.t     <- folds.t$tune_grid[[1]]
    fitname     <- "all_quants"
  } else {
    stop("Choose fine or coarse for round")
  }

  ## Set filenames
  save_filename <- paste(
    outpath
    , "/"
    , "tuning_"
    , round
    , "_"
    , folds.t$bootid
    , "_"
    , folds.t$id
    , "_"
    , paste("grid", "-", fitname, sep = "")
    , "_"
    , fitting_scale
    , "_"
    , fitting_focus
    , "_"
    , use_lat_lon
    , "_"
    , hypergrid_id
    , ".Rds"
    , sep = "")

  ## Check if saved file exists and not overwrite
  if (file.exists(save_filename) && !overwrite) {
    message("file already exists and can be loaded, skipping processing")
    return(save_filename)
  }

 this_quant_fits <- purrr::map(seq_len(nrow(grid.t)), .f = function(i) {

  grid.tt <- grid.t[i, ]

  if (round == "fine") {
    quantile.t <- grid.tt$quantile
    lambda_vec <- grid.tt$lambda
    eval_scale <- grid.tt$eval_scale
    grid.tt    <- grid.tt |> dplyr::select(-c(lambda, eval_scale, quantile))
  }

  message(sprintf(
    "custom_alt_tune_grid checkpoint A: round=%s bootid=%s fold=%s row=%d/%d trees=%s mtry=%s min_n=%s sample.fraction=%s max.depth=%s"
  , round, folds.t$bootid, folds.t$id, i, nrow(grid.t)
  , grid.tt$trees, grid.tt$mtry, grid.tt$min_n, grid.tt$sample.fraction, grid.tt$max.depth
  ))

  ## Update workflow for this CV-fold hyperparameter combination
  model <- workflow.t |>
    extract_spec_parsnip() |>
    finalize_model(grid.tt)

  workflow.t <- workflow.t |> update_model(model)

  ## Extract the testing data
  pred_to <- assessment(folds.t$splits[[1]])

  message("custom_alt_tune_grid checkpoint B: starting fit()")

  ## Fit on training data
  trained <- fit(workflow.t, data = analysis(folds.t$splits[[1]]))

  message("custom_alt_tune_grid checkpoint C: fit() complete")

  ## Extract the fit
  fit_parsnip <- workflows::extract_fit_parsnip(trained)
  fit_ranger  <- fit_parsnip$fit

  ## Get the recipe and bake on the data for asessement
  mold   <- workflows::extract_mold(trained)
  forged <- hardhat::forge(new_data = pred_to, blueprint = mold$blueprint)
  X_new  <- forged$predictors

  message("custom_alt_tune_grid checkpoint D: starting predict()")

  ## Predict on testing data
  rp <- predict(
    fit_ranger
  , data        = X_new
  , type        = "quantiles"
  , quantiles   = quantile.t
  , num.threads = 1
  )

  message("custom_alt_tune_grid checkpoint E: predict() complete")

  ## Predictions
  q_hat <- rp$predictions

  ## threshold for tail weighting for higher quantiles
  qthresh <- ifelse(fitting_scale == "prob", 0.05, qlogis(0.05))

  ## Compute metric
  pred_loss <- apply(seq_along(quantile.t) |> matrix(), 1, FUN = function(j) {

    tau <- quantile.t[j]

    ## Tail emphasis only for high quantiles (example)
    if (tau >= 0.7) {

      a <- score_tau(
        truth        = pred_to$y
      , estimate     = q_hat[, j]
      , case_weights = as.numeric(pred_to$case_wt)
      , quantile     = tau
      , threshold    = qthresh
      , lambda       = lambda_vec
      )
      a <- data.frame(loss = a) |> mutate(lambda = lambda_vec) |> mutate(eval_scale = fitting_scale, .before = 1)
      rownames(a) <- NULL

    } else {

      a <- pinball_loss(
        truth        = pred_to$y
      , estimate     = q_hat[, j]
      , case_weights = as.numeric(pred_to$case_wt)
      , quantile     = tau
      )
      a <- data.frame(loss = a) |> mutate(lambda = 0) |> mutate(eval_scale = fitting_scale, .before = 1)
      rownames(a) <- NULL

    }

    a |> mutate(quantile = tau, .before = 1)

  }) |>
  (\(x) do.call("rbind", x))()

  cbind(pred_loss, grid.tt) |> mutate(bootid = folds.t$bootid, fold = folds.t$id, .before = 1)

})

 all_quant_fits  <- this_quant_fits |> bind_rows()

 saveRDS(all_quant_fits, save_filename)

 save_filename

}
