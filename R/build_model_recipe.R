#' Build the model recipe
#'
#'
#' @title build_model_recipe

#' @param dat splitted_data
#' @param fitting_focus fitting to all non-humans or to humans
#' @param use_lat_lon whether or not to use lat and lon as covariates
#'
#' @return model recipe
#' @author Morgan Kain
#' @export

build_model_recipe <- function(dat, fitting_focus, use_lat_lon) {

modrec <- recipe(y ~ ., data = dat$outer_train) |>
    ## Some extra safety for factors
    step_string2factor(all_nominal_predictors()) |>
    step_other(all_nominal_predictors(), threshold = 0.005) |>
    step_novel(all_nominal_predictors()) |>
    ## Stripping of very highly correlated predictors and those with low variance
    step_nzv(all_numeric_predictors()) |>
    step_corr(all_numeric_predictors(), threshold = 0.95) |>
    ## Center and scale all numeric predictors
    step_center(all_numeric_predictors()) |>
    step_scale(all_numeric_predictors()) |>
    ## ID columns not to be used in model fitting
    update_role(block_id, new_role = "id") |>
    update_role(raw_id, new_role = "id")
if (!use_lat_lon) {
    modrec <- modrec |>
        update_role(lon, new_role = "id") |>
        update_role(lat, new_role = "id")
}

 if (fitting_focus == "Human") {
   modrec <- modrec |> update_role(Species, new_role = "id")
 }

 modrec

}
