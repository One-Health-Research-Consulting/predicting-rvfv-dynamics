#' Build Full Prediction Set. Build full Africa covaraite set for prediction
#'
#'
#' @title build_full_prediction_set

#' @param dat full Africa exported spatial covariates
#' @param model_dat
#' @param species_list species list in the empirical data
#' @param species species for which to make full-Africa predictions
#' @param covs_to_keep same covariates as used in the function finalize_data
#' @param fitting_focus fitting to all non-humans or to humans
#'
#' @return tibble of cleaned data
#' @author Morgan Kain
#' @export

build_full_prediction_set <- function(dat, model_dat, species_list, species, covs_to_keep, fitting_focus) {

  dat <- dat |>
    mutate(
     soil_texture  = plyr::mapvalues(soil_texture, from = "UNK", to = "UNK_texture")
   , soil_drainage = plyr::mapvalues(soil_drainage, from = "UNK", to = "UNK_drainage")
    )

  ## Load csv of covariates to use
  covs_to_keep <- read.csv(covs_to_keep) |> pull(covs_to_keep)

  dat <- dat |>
      dplyr::select(index, x, y, all_of(covs_to_keep)) |>
      rename(lon = x, lat = y)

  if (species %in% species_list) {
    dat <- dat |> mutate(Species = species, Species_weight = 1)
  } else if (species == "non-human") {
    res_w <- compute_species_weights_knn(
        obs_df         = model_dat
      , pred_df        = dat
      , species_col    = "Species"
      , lon            = "lon"
      , lat            = "lat"
      , k              = 100
      , h_km           = 400
      , study_id_col   = NULL
      , n_weight_col   = "N"
      , n_weight_power = 0.5
      , tau            = 5.0
      , chunk_size     = 20000)
    dat <- dat |> cbind(res_w$W |> as.data.frame())
    dat <- dat |> pivot_longer(cols = all_of(species_list), names_to = "Species", values_to = "Species_weight")
  } else {
    stop("Choose a species used in empirical fitting or All to marginalize over species for predictions")
  }

  dat |>
    group_by(index) |>
    mutate(point_id = seq_len(n()), .before = 1) |>
    ungroup() |>
    mutate(point_id = point_id + (index - 1) * n_distinct(point_id))

}
