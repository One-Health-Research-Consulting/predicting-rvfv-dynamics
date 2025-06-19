#' Determine Data Needs. Build a somewhat arbitrary ranking of sources to look back through for 
#' improving the dataset
#'
#'
#' @title Build Data Needs

#' @param cleaned_data nested tibble of cleaned data
#'
#' @return data frame of data priorities
#' @author Morgan Kain
#' @export

determine_data_needs <- function(cleaned_data) {
  
  sero_data <- rbind(
    cleaned_data[cleaned_data$dataset == "sero_data_bron", ]$cleaned_data[[1]] %>% mutate(Source = "Bron et al. 2021")
  , cleaned_data[cleaned_data$dataset == "sero_data_clark", ]$cleaned_data[[1]] %>% mutate(Source = "Clark et al. 2019")
  ) %>% 
    arrange(Year, Country) %>% 
    left_join(
      .
      , cleaned_data[cleaned_data$dataset == "Africa_administrative_boundaries_wa", ]$raw_data[[1]] %>%
        rename(Region = region) %>% 
        mutate(Region = plyr::mapvalues(Region, from = "Nothern Cape", to = "Northern Cape")) %>%
        dplyr::select(-X)
    ) %>%
    mutate(lat_lon_basis = ifelse(!is.na(lat), "Region", "Country")) %>%
    ## And country centroids for data without ADM1 region
    left_join(
      .
      , cleaned_data[cleaned_data$dataset == "Africa_country_boundaries_wa", ]$raw_data[[1]] %>% 
        dplyr::select(-c(X, Country_Code)) %>%
        rename(lat_c = lat, lon_c = lon, area_c = area)
    ) %>%
    mutate(
      lat = ifelse(is.na(lat), lat_c, lat)
      , lon = ifelse(is.na(lon), lon_c, lon)
      , area = ifelse(is.na(area), area_c, area)
    ) %>%
    dplyr::select(-c(lat_c, lon_c, area_c, Country_Code)) %>%
    mutate(
      just_pos_sero = ifelse(Seroprevalence == 0, NA, Seroprevalence)
    ) %>%
    dplyr::select(-just_pos_sero) %>%
    relocate(Title, Authors, Source, .after = lat_lon_basis) %>%
    group_by(Title, Authors, Source) %>%
    summarize(
      , n_points  = n()
      , avg_N     = mean(N, na.rm = T)
      , prop_points_missing_ADM1 = length(which(is.na(Region)))
      , mean_area = mean(area, na.rm = T)
    ) %>% 
    ungroup() %>%
    arrange(desc(mean_area)) %>% 
    mutate(area_score = seq(n())) %>%
    arrange(desc(n_points)) %>%
    mutate(points_score = seq(n())) %>%
    arrange(desc(avg_N)) %>%
    mutate(N_score = seq(n())) %>%
    mutate(importance_score = area_score + points_score + N_score) %>%
    arrange(importance_score) %>% 
    mutate(importance_score = seq(n())) %>%
    dplyr::select(-c(area_score, points_score, N_score)) %>%
    mutate(source_checked = "No", .before = 1)
  
  return(sero_data)

}
