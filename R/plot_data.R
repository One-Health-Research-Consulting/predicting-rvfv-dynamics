#' Clean Data. Clean raw serology and case datasets (along with other helper data files as needed)
#'
#'
#' @title clean_data

#' @param model_data same as named target
#' @param prepared_covariates same as named target
#' @param finalized_data same as named target
#'
#' @return Plot of data
#' @author Morgan Kain
#' @export

plot_data <- function(model_data, prepared_covariates, finalized_data) {

    model_data$data_for_fitting[[1]] %>% 
    left_join(., ) %>%
    
      mutate(y = plogis(y)) %>% mutate(
        alpha_scaling = ifelse(y < 0.05, 0, 1)
      ) %>% rename(Seroprevalence = y) %>% rename(x = Longitude, y = Latitude) %>% {
        ggplot(.) + 
          geom_tile(
            data = prepared_covariates
            , aes(x, y, fill = glw_cattle)) +
          scale_fill_gradient(low = "grey80", high = "black", name = "Scaled
Average
Precipitation") +
          geom_sf(
            data = (finalized_data %>% filter(dataset == "country_epidemics") %>%
                      pull(cleaned_data))[[1]] %>% filter(Outcome == "Epidemic") %>%
              dplyr::select(country, geometry) %>% distinct() %>% st_as_sf()
            , fill = NA, color = "dodgerblue2", linewidth = 0.5
          ) +
          coord_sf() +
          geom_sf(
            data = (finalized_data %>% filter(dataset == "country_epidemics") %>%
                      pull(cleaned_data))[[1]] %>% filter(Outcome == "Inter-Epidemic Cases") %>%
              dplyr::select(country, geometry) %>% distinct() %>% st_as_sf()
            , fill = NA, color = "goldenrod2", linetype = "dashed", linewidth = 0.5
          ) +
          coord_sf() +
          geom_point(aes(x, y, colour = Seroprevalence, size = N, alpha = alpha_scaling)) +
          geom_point(
            data = (finalized_data %>% filter(dataset == "human_cases") %>%
                      pull(cleaned_data))[[1]] %>% rename(x = Longitude, y = Latitude)
            , aes(x, y, size = Scaled_Cases)
            , shape  = 4
            , colour = "firebrick3"
          ) +
          scale_alpha_binned(range = c(0.3, 0.7)) +
          guides(alpha = FALSE) +
          scale_colour_viridis_b()
      }
  
}

more_data_plots <- function(model_data, prepared_covariates, finalized_data, africa_regions) { 
  
  points_sf <- st_as_sf(model_data$data_for_fitting[[1]]
                        , coords = c("Longitude", "Latitude"), crs = 4326)
  points_sf <- st_transform(points_sf, st_crs(africa_regions))
  points_with_region <- st_join(points_sf, africa_regions[, c("country", "region")], join = st_within) %>%
    mutate(
      longitude = st_coordinates(.)[, 1]
    , latitude  = st_coordinates(.)[, 2]
    )
  points_with_region <- points_with_region %>% st_drop_geometry() %>%
    mutate(country = countrycode(country, origin = "iso3c", destination = "country.name"))
  
  country_plot <- points_with_region %>% group_by(country) %>% 
    summarize(pts = n(), tot_n = sum(N)) %>% 
    arrange(tot_n) %>% 
    mutate(country = factor(country, levels = unique(country))) %>% 
    filter(!is.na(country)) %>%
    rename(
      Total_Entries = pts
    , Total_N       = tot_n
    ) %>% 
    pivot_longer(-country) %>% {
      ggplot(., aes(value, country)) + 
        geom_point() +
        theme(
          axis.text.x = element_text(size = 10)
        , axis.text.y = element_text(size = 10)
        ) +
        facet_wrap(~name, scales = "free")
    }
  
  country_hist <- points_with_region %>% group_by(country) %>%
    mutate(nvals = n()) %>% ungroup() %>% 
    filter(nvals > 10) %>% 
    filter(!is.na(country)) %>% 
    mutate(y = plogis(y)) %>% {
      ggplot(., aes(x = y)) + 
        geom_histogram() +
        theme(
          axis.text.x = element_text(size = 10)
        , axis.text.y = element_text(size = 10)
        , strip.text.x = element_text(size = 11)
        ) +
        facet_wrap(~country, scales = "free")
    }
  
  epi_dens <- points_with_region %>%
    mutate(y = plogis(y)) %>% {
      ggplot(., aes(x = y)) + 
        geom_density(aes(fill = Outbreak_Numeric)
                     , colour = NA, alpha = 0.5) +
        scale_fill_brewer(palette = "Dark2") +
        theme(
          axis.text.x = element_text(size = 10)
          , axis.text.y = element_text(size = 10)
          , strip.text.x = element_text(size = 11)
        ) 
    }
  
  scatter1 <- points_with_region %>% {
    ggplot(., aes(Annual_Precipitation, y)) + 
      geom_point()
  }
  
  scatter2 <- points_with_region %>% {
    ggplot(., aes(Mean_Temperature_of_Coldest_Quarter, y)) + 
      geom_point()
  }
  
  sero_vs_cases <- points_with_region %>% 
    mutate(y = plogis(y)) %>%
    group_by(country) %>% 
    summarize(
      median_sero = quantile(y, 0.5)
    , lwr_sero    = quantile(y, 0.20)
    , upr_sero    = quantile(y, 0.80)
      ) %>% 
    rename(Country = country) %>%
    left_join(
      .
    , finalized_data$cleaned_data[[9]] %>%
      group_by(Country) %>%
      summarize(Total_Scaled_Cases = sum(Scaled_Cases))
    ) %>% {
      ggplot(., aes(median_sero, Total_Scaled_Cases)) + 
        geom_point() +
        geom_errorbar(aes(xmin = lwr_sero, xmax = upr_sero)) +
        xlab("Seroprevalence")
    }

  return(
    list(
      country_plot
    , country_hist
    , epi_dens
    , scatter1
    , scatter2
    , sero_vs_cases
    )
  )
  
}



