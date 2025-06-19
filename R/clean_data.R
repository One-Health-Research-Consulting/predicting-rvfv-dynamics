#' Clean Data. Clean raw serology and case datasets (along with other helper data files as needed)
#'
#'
#' @title clean_data

#' @param raw_data nested tibble of raw data
#'
#' @return nested tibble of cleaned data
#' @author Morgan Kain
#' @export

clean_data <- function(raw_data) {
  
raw_data %<>% mutate(cleaned_data = NA, summarized_data = NA)
  
####
## Serology Data
####

## Data from Bron et al. 2021 which extends Clark et al. 2018
sero_data_bron <- raw_data[raw_data$dataset == "sero_data_bron", ]$raw_data[[1]] %>%
  dplyr::select(ADM_0, ADM1_name, YEAR, OUTBREAK2, SPECIES, SAMPLE_SIZE, POSITIVE, RAW_PROPORTION, SOURCE) %>%
  rename(
    N = SAMPLE_SIZE, Seroprevalence = RAW_PROPORTION, N_pos = POSITIVE, Year = YEAR, Species = SPECIES
  , Country = ADM_0, Region = ADM1_name, outbreak = OUTBREAK2
  ) %>% 
  mutate(
    Year           = as.numeric(Year)
  , Seroprevalence = as.numeric(Seroprevalence)
  , N_pos          = as.numeric(N_pos)
  , outbreak       = ifelse(outbreak == "No", 0, 1)
  ) %>% 
  filter(
    !is.na(Seroprevalence)
  , !grepl("bat", Species)
  , !grepl("rousette", Species)
  , !grepl("human", Species)
 # , grepl("goat|sheep|cattle|ruminants|wildlife|donkeys|camels|water buffalo", Species)
  ) %>% 
  ## Getting full names of countries from three letter codes
  left_join(
    .
  , raw_data[raw_data$dataset == "africa_country_codes", ]$raw_data[[1]]
  ) %>%
  dplyr::select(-Country) %>% rename(Country = Country_Name) %>%
  relocate(Country, .before = 1) %>%
  filter(!is.na(Country)) %>%
  ## Adjusting names of ADM1 regions so they match with the calculated centroids of these regions
  left_join(
    .
  , raw_data[raw_data$dataset == "correcting_ADM1_names_sero", ]$raw_data[[1]]
  ) %>%
  mutate(Region = ifelse(!is.na(Matched_Region), Matched_Region, Region)) %>%
  dplyr::select(-Matched_Region) %>% 
  left_join(
    .
  , raw_data[raw_data$dataset == "bron_sources", ]$raw_data[[1]] %>%
    dplyr::select(TITLE, URL, SOURCE) %>% rename(Title = TITLE, Authors = URL)
  ) %>% dplyr::select(-SOURCE)

## Data from Clark et al. 2018 which has a number of additional studies with serology
## data that Bron et al. 2021 did not use for w/e reason
sero_data_clark <- raw_data[raw_data$dataset == "sero_data_clark", ]$raw_data[[1]] %>% 
  mutate(
    Title   = str_trim(Title)
  , Country = str_trim(Country)
  ) %>%
  filter(Title %in% raw_data[raw_data$dataset == "clark_sources_needed", ]$raw_data[[1]]$Title) %>% 
  dplyr::select(-Typeofstudy) %>%
  rename(N = `Sample.size`, Year = StudyYear) %>%
  pivot_longer(-c(Country, N, Year, outbreak, Title, Authors), names_to = "Species", values_to = "Seroprevalence") %>%
  filter(!grepl("human", Species)) %>%
  mutate(
      Year           = as.numeric(Year)
    , Seroprevalence = as.numeric(Seroprevalence) / 100
    , N              = as.numeric(N)
    , N_pos          = round(Seroprevalence * N)
  ) %>% 
  filter(!is.na(Seroprevalence)) %>%
  mutate(Region = NA, .after = Country) %>%
  dplyr::select(Country, Region, Year, outbreak, Species, N, N_pos, Seroprevalence, Title, Authors) %>%
  mutate(
    Country = plyr::mapvalues(
      Country
    , from = c("Zimbawe", "south africa", "kenya", "Western Sahara", "Mayotte", "Tanzania")
    , to = c("Zimbabwe", "South Africa", "Kenya", "Western Sahara (disputed/UN code)", "Mayotte (French territory)", "Tanzania, United Republic of")
    )
  )

sero_data <- rbind(
  sero_data_bron  %>% mutate(Source = "Bron et al. 2021")
, sero_data_clark %>% mutate(Source = "Clark et al. 2018")
) %>% arrange(Year, Country)

## Add to data tibble
raw_data[raw_data$dataset == "sero_data_bron", ]$cleaned_data <- sero_data_bron %>% list()
raw_data[raw_data$dataset == "sero_data_clark", ]$cleaned_data <- sero_data_clark %>% list()

sero_data %<>%
  dplyr::select(-c(Title, Authors, Source)) %>%
  ## Get the centroids of the ADM1 Regions
  left_join(
    .
    , raw_data[raw_data$dataset == "Africa_administrative_boundaries_wa", ]$raw_data[[1]] %>%
      rename(Region = region) %>% 
      mutate(Region = plyr::mapvalues(Region, from = "Nothern Cape", to = "Northern Cape")) %>%
      dplyr::select(-X)
  ) %>%
  mutate(lat_lon_basis = ifelse(!is.na(lat), "Region", "Country")) %>%
  ## And country centroids for data without ADM1 region
  left_join(
    .
    , raw_data[raw_data$dataset == "Africa_country_boundaries_wa", ]$raw_data[[1]] %>% 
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
    , rel_sero_w0   = Seroprevalence - mean(Seroprevalence, na.rm = T)
    , rel_sero_wo0  = Seroprevalence - mean(just_pos_sero, na.rm = T)
  ) %>%
  dplyr::select(-just_pos_sero)

raw_data %<>% 
  rbind(
    .
    , tibble(dataset = "sero_data", raw_data = NA, cleaned_data = sero_data %>% list(), summarized_data = NA)
  )

####
## Case Data
####

## Data from Bron et al. 2021 which extends Clark et al. 2018
rvf_outbreaks_bron <- raw_data[raw_data$dataset == "case_data_bron", ]$raw_data[[1]] %>%
  dplyr::select(ADM_0, ADM1_name, YEAR, CASES, SPECIES) %>%
  dplyr::rename(
    Species = SPECIES, country_name = ADM_0, Region = ADM1_name
  , Cases   = CASES, Year = YEAR
  ) %>%
  mutate(Cases = as.numeric(Cases)) %>%
  filter(
    !grepl("bat", Species)
  , !grepl("rousette", Species)
  , !grepl("human", Species)
 # , grepl("goat|sheep|cattle|ruminants|wildlife|donkeys|camels|water buffalo", Species)
  ) %>% 
  left_join(
    .
  , raw_data[raw_data$dataset == "africa_country_codes", ]$raw_data[[1]] %>% 
     dplyr::rename(country_name = Country, Country = Country_Name)
  ) %>%
  dplyr::select(-country_name) %>% 
  relocate(Country, .before = 1) %>%
  relocate(Cases, .after = "Species") %>%
  filter(!is.na(Country)) %>%
  ## Adjusting names of ADM1 regions so they match with the calculated centroids of these regions
  left_join(
    .
  , raw_data[raw_data$dataset == "correcting_ADM1_names_cases", ]$raw_data[[1]]
  ) %>%
  mutate(Region = ifelse(!is.na(Matched_Region), Matched_Region, Region)) %>%
  dplyr::select(-Matched_Region) %>%
  ## Get the centroids of the ADM1 Regions
  left_join(
    .
  , raw_data[raw_data$dataset == "Africa_administrative_boundaries_wa", ]$raw_data[[1]] %>%
     rename(Region = region) %>% 
     mutate(Region = plyr::mapvalues(Region, from = "Nothern Cape", to = "Northern Cape")) %>%
    dplyr::select(-X)
  ) %>% 
  dplyr::select(-Country_Code) %>%
  mutate(lat_lon_basis = ifelse(!is.na(lat), "Region", "Country")) %>%
  relocate(lat, lon, lat_lon_basis, .before = "Cases") %>%
  left_join(
    .
  , raw_data[raw_data$dataset == "Africa_country_boundaries_wa", ]$raw_data[[1]] %>% 
     dplyr::select(-c(X, Country_Code)) %>% 
    rename(lat_c = lat, lon_c = lon, area_c = area)
  ) %>%
  mutate(
    lat = ifelse(is.na(lat), lat_c, lat)
  , lon = ifelse(is.na(lon), lon_c, lon)
  , area = ifelse(is.na(area), area_c, area)
  ) %>%
  dplyr::select(-c(lat_c, area_c, lon_c, area))

## More recent WAHIS data
rvf_outbreaks_wahis_recent <- raw_data[raw_data$dataset == "rvf_outbreaks_wahis", ]$raw_data[[1]] %>% 
  dplyr::select(
    species, standardized_taxon_name, country_name, level1_name
    , outbreak_start_date, longitude, latitude, cases
  ) %>% 
  rename(Country = country_name) %>%
  mutate(
    Country = tools::toTitleCase(Country)
    , outbreak_start_date = as.Date(outbreak_start_date)
    , Year = format(outbreak_start_date, format = "%Y") %>% as.numeric()
  ) %>% 
  rename(Region = level1_name, Cases = cases, Species = species, lon = longitude, lat = latitude) %>%
  mutate(lat_lon_basis = ifelse(!is.na(lat), "From WAHIS")) %>%
  dplyr::select(Country, Region, Year, Species, lat, lon, lat_lon_basis, Cases) %>%
  filter(grepl("cattle|sheep|goat", Species)) %>%
  ## dropping a tiny bit of overlap that is already in the Bron data (just a bit from 2020)
  filter(
    Year >= 2020
  , !(Country == "Libya" & Year == 2020 & Region %in% c("al kufrah", "wadi al hayat", "wadi ash shati'"))
  , !(Country == "Mauritania" & Year == 2020 & Region %in% c("tagant", "brakna"))
  )

## Combine
rvf_outbreaks <- rbind(rvf_outbreaks_bron, rvf_outbreaks_wahis_recent)
  
## Add to data tibble
raw_data[raw_data$dataset == "case_data_bron", ]$cleaned_data <- rvf_outbreaks_bron %>% list()
raw_data[raw_data$dataset == "rvf_outbreaks_wahis", ]$cleaned_data <- rvf_outbreaks_wahis_recent %>% list()

raw_data %<>% 
  rbind(
    .
  , tibble(dataset = "rvf_outbreaks", raw_data = NA, cleaned_data = rvf_outbreaks %>% list(), summarized_data = NA)
  )

####
## Linking each serology datapoint to all outbreaks by time and distance
## NOTE: Can then follow up with further processing for distance and/or time 
##       thresholds or kernel waiting or something
####

for (i in 1:nrow(sero_data)) {
  
  lat_lon_pair   <- sero_data[i, ] %>% dplyr::select(lat, lon) %>% unlist()
  possible_links <- rvf_outbreaks %>% 
    #filter(Year >= (sero_data[i, ]$Year - 5) & Year <= sero_data[i, ]$Year)
    filter(Year <= sero_data[i, ]$Year) 
  
  if (nrow(possible_links) > 0) {
    possible_links %<>%  
      mutate(entry = seq(n())) %>% 
      group_by(entry) %>%
      mutate(
        dist_d = (distm(c(lon, lat), c(lat_lon_pair[2], lat_lon_pair[1]), fun = distHaversine) / 1000)[, 1]
        , time_d = sero_data[i, ]$Year - Year
      ) %>%
      ungroup() %>%
      mutate(sero_entry = i, .before = 1)
    
    if (i == 1) {
      full_links <- possible_links
    } else {
      full_links <- rbind(full_links, possible_links)
    }
  }
  
}

full_links %<>% left_join(
  sero_data %>% mutate(sero_entry = seq(n()), .before = 1) %>%
    dplyr::select(sero_entry, N, Seroprevalence)
)

raw_data %<>% 
  rbind(
    .
  , tibble(dataset = "linked_epidemics", raw_data = NA, cleaned_data = full_links %>% list(), summarized_data = NA)
  )
  

####
## Finally, calculate a summary of mean and variance in seroprevalence for ADM1 regions 
## attempting to calculate a mean by ignoring the epidemics 
####

sero_data_summarized <- sero_data %>% 
  filter(Region != "NA") %>%
  group_by(Country, Region, Year) %>%
  summarize(
    N = sum(N), N_pos = sum(N_pos)
  ) %>% 
  mutate(prev = N_pos / N) %>%
  group_by(Country, Region) %>% 
  mutate(n_entry = n()) %>%
  ungroup( ) %>% 
  filter(n_entry > 1) %>% droplevels() %>%
  group_by(Country, Region) %>%
  mutate(
    dev_m      = prev - mean(prev)
    , one_sd     = mean(prev, na.rm = T) + sd(prev, na.rm = T)
    , above_1_sd = ifelse(prev >= one_sd, 1, 0))

sero_data_summarized.s1 <- sero_data_summarized %>%
  filter(above_1_sd == 0) %>%
  summarize(mean_p = mean(prev))

sero_data_summarized.s2 <- sero_data_summarized %>%
  summarize(
    # mean_p = mean(prev)
    var_p = var(prev)
    , max_d  = max(dev_m)
    , n      = n()
  ) 

sero_data_summarized.s <- left_join(sero_data_summarized.s1, sero_data_summarized.s2)

raw_data[raw_data$dataset == "sero_data", ]$summarized_data <- sero_data_summarized.s %>% list()

return(raw_data)

}
