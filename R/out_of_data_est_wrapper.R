#' Series of functions that are needed to make the full-Africa predictions
#' across multiple steps instead of all in one step using out_of_data_est_wrapper

#' Outer wrapper that calls the needed functions to do the first step of getting full-africa predictions.
#' This step gets the qauntile predictions from the fitted models
#' @title out_of_data_est_wrapper
#' @param xy_piece index tibble to determine what section of xy_chunked to fit in this parallel process
#' @param xy_chunked all pixels we need to make predictions for
#' @param mod_preds model predictions (target preds_with_fits_boot)
#' @param outpath where to save output parquet files
#' @param overwrite whether to overwrite parquet files or not
#' @return path to saved parquet files
#' @author Morgan Kain
#' @export

out_of_data_est_wrapper <- function(xy_piece, xy_chunked, mod_preds, fitting_focus, outpath, overwrite) {

  xy_row    <- xy_piece$chunksval
  boot_mods <- (mod_preds |> filter(bootid == xy_piece$bootid) |> pull(fitted_models))[[1]]

  predpath <- predict_model_all_A(
      fitted_model_tib  = boot_mods
    , xy_piece         = xy_piece
    , predict_data     = xy_chunked |> filter(chunk_id == xy_row) |> pull(chunk)
    , fitting_focus     = fitting_focus
    , outpath          = outpath
    , overwrite        = overwrite
  )

  predpath

}


#' Description
#' @title predict_model_all_A
#' @param fitted_model_tib path to fitted models
#' @param xy_piece index tibble to determine what section of xy_chunked to fit in this parallel process
#' @param predict_data subset pixels for this set of predictions
#' @param outpath where to save output parquet files
#' @param overwrite whether to overwrite parquet files or not
#' @return path to saved parquet files
#' @author Morgan Kain
#' @export

predict_model_all_A <- function(fitted_model_tib, xy_piece, predict_data, fitting_focus, outpath, overwrite) {

  predict_data <- predict_data[[1]]

  ## Set filenames
  save_filename <- paste(
      outpath
    , "boot_"
    , xy_piece$bootid
    , "_chunk_"
    ,  xy_piece$chunksval
    , "_"
    , fitting_focus
    , ".parquet"
    , sep = "")

  ## Check if saved file exists and not overwrite
  if (file.exists(save_filename) && !overwrite) {
    message("file already exists and can be loaded, skipping processing")
    return(save_filename)
  }

  ## Add in irrelevant id cols if missing to "master" data
  if ("block_id" %notin% names(predict_data)) {
    predict_data <- predict_data |> mutate(block_id = NA)
    }
  if ("lon" %notin% names(predict_data)) {
    predict_data <- predict_data |> mutate(lon = NA)
    }
  if ("lat" %notin% names(predict_data)) {
    predict_data <- predict_data |> mutate(lat = NA)
    }

  all_preds <- purrr::map(seq_len(nrow(fitted_model_tib)), .f = function(j) {

    ## Read in this model fit
    modfit         <- readRDS(fitted_model_tib$mod_path[j])
    modd          <- modfit$full_fitted_workflow[[1]]
    quantile.t    <- modfit$quantile
    quantile_name <- paste("Q", paste(quantile.t * 100, "%", sep = ""), sep = "")

    ## Prepare to predict on the new data with the model recipe extracted from the
    ## full model fitted workflow
    rec_prep <- extract_recipe(modd)
    x_new    <- bake(rec_prep, new_data = predict_data)
    eng      <- extract_fit_engine(modd)  ## Get the ranger engine
    pred_q   <- predict(eng, data = x_new, type = "quantiles", quantiles = quantile.t, num.threads = 1) ## Call ranger directly for quantiles

    cleanedvals <- tibble(
      bootid     = fitted_model_tib$bootid[1]
    , Prediction = pred_q$predictions[, 1]
    ) |> bind_cols(
        predict_data |>
        dplyr::select(point_id, index, Species_weight)) |>
      group_by(index) |>
      mutate(Prediction_S = weighted.mean(Prediction, Species_weight), .after = Prediction) |>
      group_by(index) |>
      dplyr::slice(1) |>
      ungroup() |>
      dplyr::select(Prediction_S) |>
      rename(!!quantile_name := Prediction_S)

    cleanedvals

  })

  all_preds <- all_preds |> bind_cols()

  all_preds <- all_preds |>
    mutate(bootid = fitted_model_tib$bootid[1], .before = 1) |>
    bind_cols(predict_data |> group_by(index) |> dplyr::slice(1) |> ungroup() |> dplyr::select(point_id, index))

  write_parquet(all_preds, save_filename, compression = "gzip", compression_level = 5)

  save_filename

}


#' Description
#' @title predict_model_all_B
#' @param preds_tib target raw_files_list_organized.preds
#' @param cdf_params target raw_files_list_organized.cdfpars
#' @param fitting_scale target fitting_scale
#' @param outpath1 path to save summarized cdfs
#' @param outpath2 path to save full cdfs
#' @param overwrite whether to overwrite parquet files or not
#' @return path to saved parquet files
#' @author Morgan Kain
#' @export

predict_model_all_B <- function(preds_tib, cdf_params, fitting_scale, outpath1, outpath2, fitting_focus, overwrite) {

  preds_tib <- preds_tib[[1]]

  ## Set filenames
  save_filename1 <- paste(
    outpath1
    , "chunk_"
    , preds_tib$chunk_up[1]
    , "_"
    , fitting_focus
    , ".parquet"
    , sep = "")

  save_filename2 <- paste(
    outpath2
    , "chunk_"
    , preds_tib$chunk_up[1]
    , "_"
    , fitting_focus
    , ".parquet"
    , sep = "")

  ## Check if saved file exists and not overwrite
  if (file.exists(save_filename1) && !overwrite) {
    message("file already exists and can be loaded, skipping processing")
    return(c(summarized_predictions = save_filename1, full_cdfs = save_filename2))
  }

  cdfp <- cdf_params |> unnest(cdf_params)

  preds_tib <- preds_tib |>
    dplyr::select(-chunk_up) |>
    pivot_longer(-c(point_id, raw_id, index, bootid), names_to = "Quantile", values_to = "Prediction") |>
    mutate(id_by_boot = interaction(index, bootid, sep = "-"))

  map_cdfs   <- build_cdf_pdf_alt(
    preds               = tibble(chunk = preds_tib |> list())
    , fitting_scale      = fitting_scale
    , cdfp              = cdfp
    , uni_point_id_name = "id_by_boot"
    , save_filename1     = save_filename1
    , save_filename2     = save_filename2
    , debugging         = FALSE)

  map_cdfs

}
