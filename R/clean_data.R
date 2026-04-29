#' Clean Data. Clean raw serology and case datasets (along with other helper data files as needed)
#'
#'
#' @title clean_data

#' @param raw_data nested tibble of raw data
#' @param squeeze_prior adjustment to proportions for inverse logit
#' @param africa_regions ADM regions for all African countries
#' @param fitting_scale what scale to use to fit the model (probability or logit)
#' @param fitting_focus fit to humans or non-humans
#'
#' @return nested tibble of cleaned data
#' @author Morgan Kain
#' @export

clean_data <- function(raw_data, squeeze_prior, africa_regions, fitting_scale, fitting_focus) {

  raw_data <- raw_data |> mutate(cleaned_data = NA, summarized_data = NA)

  #### Serology Data ----------------------------------------------------------------------

  ## Combined, cleaned, and updated data

  sero_data <- raw_data[raw_data$dataset == "seroprevalence_data", ]$raw_data[[1]] |>
    filter(Drop == 0, Species != "Primate") |>
    dplyr::select(
        N, N_pos, Seroprevalence, Species,
        Country, Country_Location, Region_Location, SubRegion_Location, Precise_Location,
        Latitude, Longitude, Outbreak_Numeric
    )

      if (fitting_scale == "prob") {
          sero_data <- sero_data |> mutate(y = Seroprevalence, .after = Seroprevalence)
      } else if (fitting_scale == "logit") {
          sero_data <- sero_data |> mutate(y = qlogis((N_pos + squeeze_prior[1]) / (N + squeeze_prior[2])), .after = Seroprevalence)
      } else {
          stop("Choose either prob or logit for fitting_scale")
      }

  ## Choose species based on fitting_focus
  if (fitting_focus == "non-human") {
    sero_data <- sero_data |>
    filter(Species != "Human") |>
    mutate(
      Species = plyr::mapvalues(
        Species
      , from = c(
          "Buffalo", "Impala", "Kudu", "Warthog", "Antelope"   ## 5
        , "Gerenuk", "Giraffe", "Waterbuck", "Zebra" ## 4
        , "Eland", "Wildebeest", "Topi", "Elephant", "Hartebeest"  ## 5
        , "Kongoni", "Gazelle", "Lesser Kudu", "Baboon", "Rhino"  ## 5
        , "Goat, Sheep", "Cattle, Goat, Sheep", "Livestock", "Cattle, Sheep"  ## 4
        , "Camel, Goat, Sheep", "Camel, Cattle, Donkey, Goat, Sheep"  ## 2
        , "Cattle, Donkey, Goat, Horse Sheep", "Cattle, Goat"  ## 2
        , "Camel, Cattle, Goat, Sheep"  ## 1
        , "Horse", "Donkey", "Dog", "Rodent", "Rat"  ## 5
        , "Pig"  ## 1
        , "Bovine", "Ovine", "Caprine"  ## 3
        )
      , to   = c(
          "Wildlife", "Wildlife", "Wildlife", "Wildlife", "Wildlife"  ## 5
        , "Wildlife", "Wildlife", "Wildlife", "Wildlife"  ## 4
        , "Wildlife", "Wildlife", "Wildlife", "Wildlife", "Wildlife"  ## 5
        , "Wildlife", "Wildlife", "Wildlife", "Wildlife", "Wildlife"  ## 5
        , "Ruminants", "Livestock Mix", "Livestock Mix", "Livestock Mix"  ## 4
        , "Livestock Mix", "Livestock Mix"  ## 2
        , "Livestock Mix", "Livestock Mix"  ## 2
        , "Livestock Mix"  ## 1
        , "Equine", "Equine", "Urban Misc", "Urban Misc", "Urban Misc"  ## 5
        , "Urban Misc" ## 1
        , "Cattle", "Sheep", "Goat"  ## 3
        )
      )
    , Species = plyr::mapvalues(
        Species, from = c("Goat", "Sheep"), to = c("Ruminants", "Ruminants")
    )
    )

  } else {

  sero_data <- sero_data |> filter(Species == "Human")

  }

  sero_data <- sero_data |>
    mutate(Species = as.factor(Species)) |>
    mutate(raw_id = seq_len(n()))

  raw_data[raw_data$dataset == "seroprevalence_data", ]$cleaned_data <- sero_data |> list()

  #### Case Data ----------------------------------------------------------------------

  ## Prep map for region case data from Gerken et al. 2022 extended through to the present by us
  regions_sf       <- st_as_sf(africa_regions)
  country_polygons <- regions_sf |>
    group_by(country) |>
    summarise(geometry = st_union(geometry), .groups = "drop")

  ## Human data from Gerken et al. 2022 extended through to the present by us
  tdat.cases   <- (
    raw_data |>
    filter(dataset == "human_cases") |>
    pull(raw_data))[[1]] |>
    filter(Country %notin% c("Saudi Arabia", "Yemen"))

  tdat.cases.j <- st_join(
    tdat.cases |> st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326)
  , regions_sf, join = st_within) |>
    as.data.frame() |>
    bind_cols(
        tdat.cases |>
        dplyr::select(Latitude, Longitude)
      )

  tdat.epi   <- (raw_data |>
    filter(dataset == "country_epidemics") |>
    pull(raw_data))[[1]] |>
    rename(country = Country)

  tdat.epi.j <- tdat.epi |> left_join(country_polygons)

  ## Add to data tibble
  raw_data[raw_data$dataset == "human_cases", ]$cleaned_data       <- tdat.cases.j |> list()
  raw_data[raw_data$dataset == "country_epidemics", ]$cleaned_data <- tdat.epi.j |> list()

  ## Data from Bron et al. 2021 which extends Clark et al. 2018
  rvf_outbreaks_bron <- raw_data[raw_data$dataset == "case_data_bron", ]$raw_data[[1]] |>
    dplyr::select(ADM_0, ADM1_name, YEAR, CASES, SPECIES) |>
    dplyr::rename(
      Species = SPECIES, country_name = ADM_0, Region = ADM1_name
    , Cases   = CASES, Year = YEAR
    ) |>
    mutate(Cases = as.numeric(Cases)) |>
    filter(
      !grepl("bat", Species)
    , !grepl("rousette", Species)
    , !grepl("human", Species)
    ) |>
    left_join(
        raw_data[raw_data$dataset == "africa_country_codes", ]$raw_data[[1]] |>
        dplyr::rename(country_name = Country, Country = Country_Name)
    ) |>
    dplyr::select(-country_name) |>
    relocate(Country, .before = 1) |>
    relocate(Cases, .after = "Species") |>
    filter(!is.na(Country)) |>
    ## Adjusting names of ADM1 regions so they match with the calculated centroids of these regions
    left_join(raw_data[raw_data$dataset == "correcting_ADM1_names_cases", ]$raw_data[[1]]) |>
    mutate(Region = ifelse(!is.na(Matched_Region), Matched_Region, Region)) |>
    dplyr::select(-Matched_Region) |>
    ## Get the centroids of the ADM1 Regions
    left_join(
        raw_data[raw_data$dataset == "Africa_administrative_boundaries_wa", ]$raw_data[[1]] |>
        rename(Region = region) |>
        mutate(Region = plyr::mapvalues(Region, from = "Nothern Cape", to = "Northern Cape")) |>
        dplyr::select(-X)
    ) |>
    dplyr::select(-Country_Code) |>
    mutate(lat_lon_basis = ifelse(!is.na(lat), "Region", "Country")) |>
    relocate(lat, lon, lat_lon_basis, .before = "Cases") |>
    left_join(
        raw_data[raw_data$dataset == "Africa_country_boundaries_wa", ]$raw_data[[1]] |>
        dplyr::select(-c(X, Country_Code)) |>
        rename(lat_c = lat, lon_c = lon, area_c = area)
    ) |>
    mutate(
      lat = ifelse(is.na(lat), lat_c, lat)
    , lon = ifelse(is.na(lon), lon_c, lon)
    , area = ifelse(is.na(area), area_c, area)
    ) |>
    dplyr::select(-c(lat_c, area_c, lon_c, area))

  ## More recent WAHIS data
  rvf_outbreaks_wahis_recent <- raw_data[raw_data$dataset == "rvf_outbreaks_wahis", ]$raw_data[[1]] |>
    dplyr::select(
      species, standardized_taxon_name, country_name, level1_name
    , outbreak_start_date, longitude, latitude, cases
    ) |>
    rename(Country = country_name) |>
    mutate(
      Country = tools::toTitleCase(Country)
    , outbreak_start_date = as.Date(outbreak_start_date)
    , Year = format(outbreak_start_date, format = "%Y") |> as.numeric()
    ) |>
    rename(Region = level1_name, Cases = cases, Species = species, lon = longitude, lat = latitude) |>
    mutate(lat_lon_basis = ifelse(!is.na(lat), "From WAHIS")) |>
    dplyr::select(Country, Region, Year, Species, lat, lon, lat_lon_basis, Cases) |>
    filter(grepl("cattle|sheep|goat", Species)) |>
    ## dropping a tiny bit of overlap that is already in the Bron data (just a bit from 2020)
    filter(
      Year >= 2020
    , !(Country == "Libya" & Year == 2020 & Region %in% c("al kufrah", "wadi al hayat", "wadi ash shati'"))
    , !(Country == "Mauritania" & Year == 2020 & Region %in% c("tagant", "brakna"))
    )

  ## Combine
  rvf_outbreaks <- rbind(rvf_outbreaks_bron, rvf_outbreaks_wahis_recent)

  ## Add to data tibble
  raw_data[raw_data$dataset == "case_data_bron", ]$cleaned_data      <- rvf_outbreaks_bron |> list()
  raw_data[raw_data$dataset == "rvf_outbreaks_wahis", ]$cleaned_data <- rvf_outbreaks_wahis_recent |> list()

  raw_data <- raw_data |>
    rbind(tibble(dataset = "rvf_outbreaks", raw_data = NA, cleaned_data = rvf_outbreaks |> list(), summarized_data = NA))

  raw_data

}
