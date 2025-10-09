#' Get Country Shape. Function to look up 3 digit country code from country text
#'
#'
#' @title get_country_shape

#' @param country_name character of country name written out
#' @param path argument for geodata::gadm
#'
#' @return character
#' @author Morgan Kain
#' @export

get_country_shape <- function(country_name, path = "data_gadm") {
  
  ## common countries with issues
  overrides <- c(
    "cote d'ivoire" = "CIV",
    "ivory coast" = "CIV",
    "congo, drc" = "COD",
    "dr congo" = "COD",
    "congo (kinshasa)" = "COD",
    "congo-brazzaville" = "COG",
    "eswatini" = "SWZ",
    "tanzania" = "TZA"
  )
  
  normalize <- function(x) {
    x |>
      stringi::stri_trans_general("Latin-ASCII") |>
      tolower() |>
      trimws()
  }
  
  # normalize input
  cname <- normalize(country_name)
  
  # match to ISO3
  iso3 <- overrides[cname]
  if (is.na(iso3)) {
    iso3 <- countrycode(country_name, origin = "country.name", destination = "iso3c",
                        warn = TRUE, nomatch = NA_character_)
  }
  
  if (is.na(iso3)) {
    message("Could not match country: ", country_name)
    return(NULL)
  }
  
  # fetch shapefile
  shape <- tryCatch(
    geodata::gadm(country = iso3, level = 0, path = path),
    error = function(e) {
      message("Error fetching GADM for ", iso3, ": ", e$message)
      NULL
    }
  )
  
  return(list(iso3 = iso3, shape = shape))
  
}


#' Filter Points in Country. Extract covariates from the covariate data frame that fall within
#' the country shape file
#'
#' @title filter_points_in_country

#' @param df covariate data
#' @param country character of country name written out
#' @param x_col lat
#' @param y_col long
#' @param crs projection
#' @param path argument for geodata::gadm
#'
#' @return character
#' @author Morgan Kain
#' @export

filter_points_in_country <- function(df, country, x_col = "x", y_col = "y",
                                     pts_crs = 4326, path = "data_gadm",
                                     keep_all = FALSE, include_border = TRUE) {
  
  cs <- get_country_shape(country, path = path)
  if (is.null(cs) || is.null(cs$shape)) stop("Could not fetch shape for: ", country)
  
  # country polygon -> sf and make valid
  shp_sf <- sf::st_as_sf(cs$shape) |> sf::st_make_valid()
  
  # data frame -> sf POINTS (assumes x = lon, y = lat by default)
  pts_sf <- sf::st_as_sf(df, coords = c(x_col, y_col), crs = pts_crs)
  
  # reproject points to match polygon CRS
  if (sf::st_crs(pts_sf) != sf::st_crs(shp_sf)) {
    pts_sf <- sf::st_transform(pts_sf, sf::st_crs(shp_sf))
  }
  
  # optional sanity check on coords that catches swapped lon/lat quickly
  if (pts_crs %in% c(4326, "EPSG:4326")) {
    xx <- sf::st_coordinates(pts_sf)[,1]
    yy <- sf::st_coordinates(pts_sf)[,2]
    if (any(xx < -180 | xx > 180, na.rm = TRUE) || any(yy < -90 | yy > 90, na.rm = TRUE)) {
      warning("Some coordinates exceed lon/lat bounds; check that x_col is longitude and y_col is latitude.")
    }
  }
  
  # point-in-polygon test (sparse = TRUE gives a list per point)
  rel <- if (include_border) {
    sf::st_intersects(pts_sf, shp_sf, sparse = TRUE)
  } else {
    sf::st_within(pts_sf, shp_sf, sparse = TRUE)
  }
  inside <- lengths(rel) > 0
  
  # build output
  out <- df %>% mutate(iso3 = cs$iso3, inside_country = inside)
  if (keep_all) return(out)
  
  return(
    list(
      masked_data = dplyr::filter(out, inside_country)
    , centroid    = terra::centroids(cs[[2]]) %>% terra::crds(., df = TRUE)
    )
  )
  
}


