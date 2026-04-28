#' Summarize predictions and join in human cases for validation
#'
#'
#' @title prep_preds_for_validation

#' @param predictions predictions from fitted model
#' @param cases empirical case data
#' @param animal_cases empirical case data
#' @param path_to_hexes path to saved hex layer
#' @return tibble of summarized cases and joined cases
#' @author Morgan Kain
#' @export

prep_preds_for_validation <- function(predictions, cases, animal_cases, human_sero, path_to_hexes) {

  region_hexes <- readRDS(path_to_hexes)[[1]]

  ## Bunch of cleanup / many various summaries of the cdf, many of which are not used here,
  ## but leaving them in as they are useful for exploration
  preds <- predictions |>
    unnest(cdf_x) |>
    left_join(
        .
       , covdat |>
         dplyr::select(lon, lat, index)) |>
    distinct() |>
    rename(x = lon, y = lat) |>
    mutate(value = seq_len(n()), var_mean_r = cdf_var / cdf_mean)

  preds2 <- preds |>
    st_as_sf(., coords = c("x", "y"), crs = st_crs(region_hexes)) |>
    st_join(., region_hexes, left = FALSE)

  ## Summarization into the hexes
  preds3 <- preds2 |>
    group_by(shapeName) |>
    summarize(
      cdf_1              = mean(cdf_1)
    , cdf_10             = mean(cdf_10)
    , cdf_50             = mean(cdf_50)
    , cdf_80             = mean(cdf_80)
    , cdf_90             = mean(cdf_90)
    , cdf_mean           = mean(cdf_mean)
    , cdf_var            = mean(cdf_var)
    , cdf_second_moment  = mean(cdf_second_moment)
    , var_mean_r         = mean(var_mean_r)
    )

  ## Some cleanup of the case data
  cases <- cases |>
    dplyr::select(Cases, Scaled_Cases, Latitude, Longitude) |>
    mutate(Cases = as.numeric(Cases)) |>
    rename(x = Longitude, y = Latitude) |>
    mutate(index = seq_len(n()))

  cases2 <- cases |>
    st_as_sf(., coords = c("x", "y"), crs = st_crs(region_hexes)) |>
    st_join(., region_hexes, left = FALSE)

  ## Summarization into the hexes
  cases3 <- cases2 |>
    group_by(shapeName) |>
    summarize(
      cases  = sum(Cases, na.rm = TRUE)
    , scases = sum(Scaled_Cases)
    ) |>
    mutate(presence = ifelse(cases > 0, 1, 0))

  ## And animal cases
  cases_a <- animal_cases |>
    group_by(longitude, latitude) |>
    summarize(total_cases = sum(cases), n_outbreak  = n()) |>
    rename(x = longitude, y = latitude) |>
    mutate(aindex = seq_len(n()))

  cases_a2 <- cases_a |>
    st_as_sf(., coords = c("x", "y"), crs = st_crs(region_hexes)) |>
    st_join(., region_hexes, left = FALSE)

  ## Summarization into the hexes
  cases_a3 <- cases_a2 |>
    group_by(shapeName) |>
    summarize(total_animal_cases = sum(total_cases), n_animal_outbreak  = n()) |>
    mutate(animal_presence = ifelse(n_animal_outbreak > 0, 1, 0))

  ## Also human seroprevalence
  human_sero1 <- human_sero |>
    filter(!is.na(Latitude), !is.na(Longitude)) |>
    rename(x = "Longitude", y = "Latitude") |>
    group_by(x, y) |>
    summarize(avg_sero = mean(Seroprevalence), tot_n = sum(N))

  human_sero2 <- human_sero1 |>
    st_as_sf(., coords = c("x", "y"), crs = st_crs(region_hexes)) |>
    st_join(., region_hexes, left = FALSE) |>
    filter(!is.na(tot_n))

  human_sero3 <- human_sero2 |>
    group_by(shapeName) |>
    summarize(
      average_human_sero = mean(avg_sero)
      , tot_N              = sum(tot_n))

  ## Joining
  df_hex <- region_hexes |>
    left_join(
        .
      , preds3 |>
        as.data.frame() |>
        dplyr::select(-geometry)) |>
    left_join(
        .
      , cases3 |>
        as.data.frame() |>
        dplyr::select(-geometry)) |>
    left_join(
        .
      , cases_a3 |>
        as.data.frame() |>
        dplyr::select(-geometry)) |>
    left_join(
        .
      , human_sero3 |>
        as.data.frame() |>
        dplyr::select(-geometry))

    tibble(
      df_hex      = df_hex |> list()
    , preds       = preds  |> list()
    , preds2      = preds2 |> list()
    , cases       = cases  |> list()
    , cases2      = cases2 |> list()
    , cases_a     = cases_a  |> list()
    , cases_a2    = cases_a2 |> list()
    , human_sero1 = human_sero1 |> list()
    )

}

get_mode <- function(x) {
  ## Create a frequency table
  tbl <- table(x)
  ## Find the name of the element with the maximum count
  mode_val <- names(which.max(tbl))
  ## Ensure the result is returned as a factor if the input was a factor
  if (is.factor(x)) {
    factor(mode_val, levels = levels(x))
  } else {
    mode_val
  }
}

## fit lms to compare "validation" data to predictions
fit_validation_lms <- function(hexpreds) {

  hexpreds <- hexpreds$df_hex[[1]] |> mutate(
    cases              = ifelse(is.na(cases), 0, cases)
  , presence           = ifelse(is.na(presence), 0, presence)
  , total_animal_cases = ifelse(is.na(total_animal_cases), 0, total_animal_cases)
  , n_animal_outbreak  = ifelse(is.na(n_animal_outbreak), 0, n_animal_outbreak)
  , animal_presence    = ifelse(is.na(animal_presence), 0, animal_presence)
  , average_human_sero = ifelse(is.na(average_human_sero), 0, average_human_sero)
  )

  ## human cases
  glm.hcases <- glm(cases ~ cdf_mean * cdf_var, family = "poisson", data = hexpreds) |> summary()
  ## animal cases
  glm.acases <- glm(total_animal_cases ~ cdf_mean * cdf_var, family = "poisson", data = hexpreds) |> summary()
  ## human seroprevalence
  glm.human_sero <- glm(average_human_sero ~ cdf_mean * cdf_var, weights = tot_N, family = "binomial"
                        , data = hexpreds |> mutate(tot_N = ifelse(is.na(tot_N), mean(tot_N, na.rm = TRUE), tot_N) |>
                        round())
  ) |>
  summary()

    tibble(
      glm.hcases     = glm.hcases |> list()
    , glm.acases     = glm.acases |> list()
    , glm.human_sero = glm.human_sero |> list()
    )

}
