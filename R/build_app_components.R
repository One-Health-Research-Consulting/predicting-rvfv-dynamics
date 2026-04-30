##' Build and export the elements for making the interactive visual
#'
#' @title build_app_components

#' @param mapdat target prepared_predictions_map
#' @param clusts target predicted_clusters_cutoffs_from_full
#' @param allcdfs target full_CDF_array
#' @param allpixels target Africa_covariate_set
#' @param regions target africa_regions
#' @param outdir location to save output
#' @param overwrite boolean to overwrite components or not
#' @return paths to saved components
#' @author Morgan Kain
#' @export

build_app_components <- function(mapdat, clusts, allcdfs, allpixels, regions, fitting_focus, outdir = "www", overwrite) {

  ### clean up mapdat and just use the main data, not all bootstraps
  mapdat <- mapdat |>
    filter(bootid == 0) |>
    dplyr::select(
      bootid, index, cdf_x
    , dist_from_lin_ord_mean, dist_from_lin_ord_max
    ) |>
    unnest(cdf_x) |>
    dplyr::select(index, cdf_mean, cdf_var, dist_from_lin_ord_mean, dist_from_lin_ord_max) |>
    left_join(allpixels |>
              group_by(index) |>
              dplyr::slice(1) |>
              dplyr::select(index, lat, lon))

  #### Add the Country to mapdat -----------------------------------------------------
    poly_sf <- regions
    pts_df  <- mapdat |> ungroup()

    pts_sf <- st_as_sf(
      pts_df
    , coords = c("lon", "lat")
    , crs = 4326
    , remove = FALSE)

    poly_sf <- poly_sf |>
      (\(x) filter(x, st_geometry_type(x) %in% c("POLYGON", "MULTIPOLYGON")))() |>
      (\(x) filter(x, !st_is_empty(x)))() |>
      st_make_valid()

    pts_sf <- st_transform(pts_sf, st_crs(poly_sf))

    pts_country <- st_join(
      pts_sf
    , poly_sf |> select(country)
    , join = st_intersects
    , left = TRUE)

    mapdat <- pts_country |> st_drop_geometry()

  mapdat <- mapdat |> filter(!is.na(country), country %notin% c("COM"))

  #### Join in the two options for groupings -----------------------------------------
  mapdat <- mapdat |>
    left_join(clusts$raw_preds_with_uncer[[1]] |> dplyr::select(index, grouping) |> rename(raw_group = grouping)
  ) |>
    left_join(clusts$rank_preds_with_uncer[[1]] |> dplyr::select(index, grouping) |> rename(rank_group = grouping)
  )

  mapdat <- mapdat |> rename(distance_from_uniform = dist_from_lin_ord_mean)

  #### Convert to numeric ---------------------------------------------------------
  mapdat <- mapdat |>
    mutate(raw_group = as.character(raw_group), rank_group = as.character(rank_group)) |>
    mutate(raw_group = plyr::mapvalues(
      raw_group
    , from = c("Uncertain", "Epidemic-Low", "Epidemic-High", "Endemic", "Endemic-Strong")
    , to   = c(5, 1, 2, 4, 3)
    )) |>
    mutate(rank_group = plyr::mapvalues(
        rank_group
      , from = c("Uncertain", "Epidemic-Low", "Epidemic-High", "Endemic", "Endemic-Strong")
      , to = c(5, 1, 2, 4, 3)
    ))

  #### Deal with the CDFs -------------------------------------------------------
  allcdfs <- allcdfs |> rename(cdf = `0`) |> mutate(bootid = 0, .before = 1)

  breaks <- seq(0, 1, by = 0.025)

  ## convert to discritized PDFs for figuring out mode at 0
  pixel_hist <- allcdfs |>
    rename(x = Prediction) |>
    group_by(bootid, index) |>
    do({
      cdf_at_breaks <- approx(.$x, .$cdf, xout = breaks, rule = 2)$y
      tibble(
        model = unique(.$bootid)
      , x_left = breaks[-length(breaks)]
      , x_right = breaks[-1]
      , x_mid = (breaks[-length(breaks)] + breaks[-1]) / 2
      , pdf = diff(cdf_at_breaks) / diff(breaks)
      )
    }) |>
    ungroup() |>
    dplyr::select(index, x_mid, pdf) |>
    rename(bin = x_mid, val = pdf)


  #### Save data files and tifs ---------------------------------------------------

  filename_list <- c(
    hist_data = paste("data_", fitting_focus, ".parquet", sep = "")
  , map_mean  = paste("cdf_mean_", fitting_focus, ".tif", sep = "")
  , map_var   = paste("cdf_var_", fitting_focus, ".tif", sep = "")
  , map_uni   = paste("cdf_distance_from_uniform_", fitting_focus, ".tif", sep = "")
  , map_cat_c = paste("cdf_cutoff_based_", fitting_focus, ".tif", sep = "")
  , map_cat_r = paste("cdf_rank_based_", fitting_focus, ".tif", sep = "")
  , map_index = paste("pixel_index_", fitting_focus, ".tif", sep = "")
  )

  write_parquet(pixel_hist, file.path(outdir, filename_list["hist_data"]))

  r_mean    <- make_raster_from_points(mapdat, "cdf_mean")
  mean_tif  <- file.path(outdir, filename_list["map_mean"])

  r_var     <- make_raster_from_points(mapdat, "cdf_var")
  var_tif   <- file.path(outdir, filename_list["map_var"])

  r_distance_from_uniform   <- make_raster_from_points(mapdat, "distance_from_uniform")
  distance_from_uniform_tif <- file.path(outdir, filename_list["map_uni"])

  r_cat1     <- make_raster_from_points(mapdat, "raw_group")
  cat1_tif   <- file.path(outdir, filename_list["map_cat_c"])

  r_cat2     <- make_raster_from_points(mapdat, "rank_group")
  cat2_tif   <- file.path(outdir, filename_list["map_cat_r"])

  r_index   <- make_raster_from_points(mapdat, "index")
  index_tif <- file.path(outdir, filename_list["map_index"])

  writeRaster(r_index, index_tif, overwrite = overwrite, NAflag = -9999)
  writeRaster(r_cat2,  cat2_tif,  overwrite = overwrite, NAflag = -9999)
  writeRaster(r_cat1,  cat1_tif,  overwrite = overwrite, NAflag = -9999)
  writeRaster(r_distance_from_uniform, distance_from_uniform_tif,  overwrite = overwrite, NAflag = -9999)
  writeRaster(r_var,  var_tif,  overwrite = overwrite, NAflag = -9999)
  writeRaster(r_mean, mean_tif, overwrite = overwrite, NAflag = -9999)

  #### Build the JASON for the html ------------------------------------------------
  layers_manifest <- list(
    list(
      name = "CDF mean",
      filename = filename_list["map_mean"],
      description = "Mean of predicted CDF (average RVF seroprevalence).",
      layer_type = "continuous"
    ),
    list(
      name = "CDF variance",
      filename = filename_list["map_var"],
      description = "Variance of predicted CDF (variation in RVF seroprevalence).",
      layer_type = "continuous"
    ),
    list(
      name = "CDF Distance from Uniform",
      filename = filename_list["map_uni"],
      description = "Difference in PDF from Uniform.
       Bluer values = more uniform = more intermediate values
       Yellower values = less uniform = more 0s or bimodality = more extreme values",
      layer_type = "continuous"
    ),
    list(
      name = "Grouping from rank cutoffs",
      filename = filename_list["map_cat_r"],
      description = "Regimes based on ranks of seroprevalence cutoffs.
        Epidemic-Low:
      Top 10% of pixels between 0-3% Seroprev
      !Top 10% of pixels >50% Seroprev
      !Top 10% of pixels between 18-35% Seroprev
    Epidemic-High:
      Top 30% of pixels between 0-3% Seroprev
      Top 20% of pixels >50% Seroprev
      !Top 10% of pixels between 18-35% Seroprev
    Endemic-0_mode:
      Top 10% of pixels between 18-35% Seroprev
      Mode at 0 Seroprev
    Endemic-non0_mode:
      Top 10% of pixels between 18-35% Seroprev
      Mode > 0 Seroprev
    Intermediate:
      All other pixels",
      layer_type = "categorical",
      categories = list(
        "1" = list(label = "Epidemic-Low", color = "#CD69C9"),
        "2" = list(label = "Epidemic-High", color = "#CD2626"),
        "3" = list(label = "Endemic-0_mode", color = "#65A369"),
        "4" = list(label = "Endemic-non0_mode", color = "#01F369"),
        "5" = list(label = "Intermediate", color = "#AAAAAA")
      )
    ),
    list(
      name = "Grouping from density cutoffs",
      filename = filename_list["map_cat_c"],
      description = "Regimes based on raw CDF-based seroprevalence cutoffs.
    Epidemic-Low:
      >50% density between 0-3% Seroprev
      <10% density above 50% Seroprev
      <25% density between 18-35% Seroprev
    Epidemic-High:
      >30% density between 0-3% Seroprev
      >10% density above 50% Seroprev
      <25% density between 18-35% Seroprev
    Endemic-0_mode:
      >25% density between 18-35% Seroprev
      Mode at 0 Seroprev
    Endemic-non0_mode:
      >25% density between 18-35% Seroprev
      Mode > 0 Seroprev
    Intermediate:
      All other pixels",
      layer_type = "categorical",
      categories = list(
        "1" = list(label = "Epidemic-Low", color = "#CD69C9"),
        "2" = list(label = "Epidemic-High", color = "#CD2626"),
        "3" = list(label = "Endemic-0_mode", color = "#65A369"),
        "4" = list(label = "Endemic-non0_mode", color = "#01F369"),
        "5" = list(label = "Intermediate", color = "#AAAAAA")
      )
    )
  )

  write_json(
    layers_manifest
  , path = file.path(outdir, paste("layers_", fitting_focus, ".json", sep = ""))
  , auto_unbox = TRUE
  , pretty = TRUE
  )

  paste("www/", filename_list, sep = "")

}


### Some helper functions
snap_coord              <- function(z, res = 0.0898) {
  round(round(z / res) * res, 5)
}
make_raster_from_points <- function(df, value_col, crs = "EPSG:4326") {
  x <- df |>
    transmute(
      lon = lon
    , lat = lat
    , value = .data[[value_col]]
    ) |>
    distinct(lon, lat, .keep_all = TRUE)

  r <- rast(x, type = "xyz", crs = crs)
  names(r) <- value_col
  r
}
