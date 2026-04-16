## See https://github.com/One-Health-Research-Consulting/remit-hotspots/issues/44

library(dplyr)
library(tidyr)
library(arrow)
library(jsonlite)
library(terra)
library(scales)

out_dir <- "www"

tar_load(prepared_predictions_map)
tar_load(predicted_clusters_cutoffs_from_full)
tar_load(Africa_covariate_set)
tar_load(africa_regions)

mapdat <- prepared_predictions_map %>% 
  filter(bootid == 0) %>%
  dplyr::select(
    bootid, index, cdf_x
  , dist_from_lin_ord_mean, dist_from_lin_ord_max
                ) %>% 
  unnest(cdf_x) %>% 
  dplyr::select(index, cdf_mean, cdf_var, dist_from_lin_ord_mean, dist_from_lin_ord_max) %>% 
  left_join(., Africa_covariate_set %>%
              group_by(index) %>% 
              dplyr::slice(1) %>% 
              dplyr::select(index, lat, lon))

## Figure out the Country
{
  poly_sf <- africa_regions
  pts_df  <- mapdat %>% ungroup()
  
  pts_sf <- st_as_sf(
    pts_df,
    coords = c("lon", "lat"),
    crs = 4326,
    remove = FALSE)
  
  poly_sf <- poly_sf %>%
    filter(st_geometry_type(.) %in% c("POLYGON", "MULTIPOLYGON")) %>%
    filter(!st_is_empty(.)) %>%
    st_make_valid()
  
  pts_sf <- st_transform(pts_sf, st_crs(poly_sf))
  
  pts_country <- st_join(
    pts_sf,
    poly_sf %>% select(country),
    join = st_intersects,
    left = TRUE)
  
  mapdat <- pts_country %>% st_drop_geometry()
  }

mapdat %<>% filter(!is.na(country), country %notin% c("COM"))

## Join in the two options for groupings
mapdat %<>% left_join(
  .
, predicted_clusters_cutoffs_from_full$raw_groups[[1]] %>% dplyr::select(index, grouping) %>%
  rename(raw_group = grouping)
) %>% left_join(
  .
, predicted_clusters_cutoffs_from_full$rank_groups[[1]] %>% dplyr::select(index, grouping) %>%
  rename(rank_group = grouping)
)

mapdat %<>% rename(distance_from_uniform = dist_from_lin_ord_mean)

allcdfs <- full_CDF_array %>% rename(cdf = `0`) %>% mutate(bootid = 0, .before = 1)

breaks <- seq(0, 1, by = 0.025)

model_hist_overlay <- allcdfs %>%
  rename(x = Prediction) %>%
  group_by(bootid, index) %>%
  do({
    cdf_at_breaks <- approx(.$x, .$cdf, xout = breaks, rule = 2)$y
    tibble(
      model = unique(.$bootid)
      , x_left = breaks[-length(breaks)]
      , x_right = breaks[-1]
      , x_mid = (breaks[-length(breaks)] + breaks[-1]) / 2
      , pdf = diff(cdf_at_breaks) / diff(breaks)
    )
  }) %>%
  ungroup() %>% 
  dplyr::select(index, x_mid, pdf)

# Match the HTML template snapping logic
grid_resolution <- 0.0898

snap_coord <- function(z, res = grid_resolution) {
  round(round(z / res) * res, 5)
}

pixel_hist <- model_hist_overlay %>% rename(bin = x_mid, val = pdf)
  
write_parquet(pixel_hist, file.path(out_dir, "data.parquet"))

make_raster_from_points_rgb <- function(df, value_col, crs = "EPSG:4326") {
  # Keep only needed cols
  x <- df %>%
    transmute(lon = snap_coord(lon),
              lat = snap_coord(lat),
              value = .data[[value_col]]) %>%
    distinct(lon, lat, .keep_all = TRUE)
  
  # Create raster from XYZ points
  r <- rast(x, type = "xyz", crs = crs)
  
  # Name layer
  names(r) <- value_col
  r
}
make_raster_from_points <- function(df, value_col, crs = "EPSG:4326") {
  x <- df %>%
    transmute(
      lon = lon,
      lat = lat,
      value = .data[[value_col]]
    ) %>%
    distinct(lon, lat, .keep_all = TRUE)
  
  r <- rast(x, type = "xyz", crs = crs)
  names(r) <- value_col
  r
}
raster_to_rgb           <- function(r, palette_fn, n = 256, alpha = 1) {
  vals <- values(r, mat = FALSE)
  rng <- range(vals, na.rm = TRUE)
  
  # Handle degenerate case
  if (!is.finite(rng[1]) || !is.finite(rng[2]) || rng[1] == rng[2]) {
    stop("Raster has invalid or zero range.")
  }
  
  # Rescale raster values to 1:n
  idx <- round(scales::rescale(vals, to = c(1, n), from = rng))
  idx[is.na(vals)] <- NA_integer_
  idx <- pmin(pmax(idx, 1), n)
  
  pal <- palette_fn(n)
  rgb_mat <- grDevices::col2rgb(pal)  # 3 x n
  
  r_r <- r
  r_g <- r
  r_b <- r
  
  values(r_r) <- ifelse(is.na(idx), NA, rgb_mat[1, idx])
  values(r_g) <- ifelse(is.na(idx), NA, rgb_mat[2, idx])
  values(r_b) <- ifelse(is.na(idx), NA, rgb_mat[3, idx])
  
  rgb_rast <- c(r_r, r_g, r_b)
  names(rgb_rast) <- c("red", "green", "blue")
  rgb_rast
}

r_mean   <- make_raster_from_points(mapdat, "cdf_mean")
mean_tif  <- file.path(out_dir, "cdf_mean.tif")
writeRaster(r_mean, mean_tif, overwrite = TRUE, NAflag = -9999)

r_var     <- make_raster_from_points(mapdat, "cdf_var")
var_tif   <- file.path(out_dir, "cdf_var.tif")
writeRaster(r_var,  var_tif,  overwrite = TRUE, NAflag = -9999)

r_distance_from_uniform   <- make_raster_from_points(mapdat, "distance_from_uniform")
distance_from_uniform_tif <- file.path(out_dir, "cdf_distance_from_uniform.tif")
writeRaster(r_distance_from_uniform, distance_from_uniform_tif,  overwrite = TRUE, NAflag = -9999)

r_cat1     <- make_raster_from_points(mapdat, "raw_group")
cat1_tif   <- file.path(out_dir, "cdf_cutoff_based.tif")
writeRaster(r_cat1,  cat1_tif,  overwrite = TRUE, NAflag = -9999)

r_cat2     <- make_raster_from_points(mapdat, "rank_group")
cat2_tif   <- file.path(out_dir, "cdf_rank_based.tif")
writeRaster(r_cat2,  cat2_tif,  overwrite = TRUE, NAflag = -9999)

r_index   <- make_raster_from_points(mapdat, "index")
index_tif <- file.path(out_dir, "pixel_index.tif")
writeRaster(r_index, index_tif, overwrite = TRUE, NAflag = -9999)

layers_manifest <- list(
  list(
    name = "CDF mean",
    filename = "cdf_mean.tif",
    description = "Mean of predicted CDF (average RVF seroprevalence).",
    layer_type = "continuous"
  ),
  list(
    name = "CDF variance",
    filename = "cdf_var.tif",
    description = "Variance of predicted CDF (variation in RVF seroprevalence).",
    layer_type = "continuous"
  ),
  list(
    name = "CDF Distance from Uniform",
    filename = "cdf_distance_from_uniform.tif",
    description = "Difference in PDF from Uniform. 
       Bluer values = more uniform = more intermediate values
       Yellower values = less uniform = more 0s or bimodality = more extreme values",
    layer_type = "continuous"
  ),
  list(
    name = "Grouping from rank cutoffs",
    filename = "cdf_rank_based.tif",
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
    filename = "cdf_cutoff_based.tif",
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
  layers_manifest,
  path = file.path(out_dir, "layers.json"),
  auto_unbox = TRUE,
  pretty = TRUE
)
