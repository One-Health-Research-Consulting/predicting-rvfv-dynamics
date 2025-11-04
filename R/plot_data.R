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
      mutate(y = plogis(y)) %>% mutate(
        alpha_scaling = ifelse(y < 0.05, 0, 1)
      ) %>% rename(Seroprevalence = y) %>% rename(x = Longitude, y = Latitude) %>% {
        ggplot(.) + 
          geom_tile(
            data = prepared_covariates
            , aes(x, y, fill = glw_cattle)) +
          scale_fill_gradient(low = "grey80", high = "black") +
          geom_sf(
            data = (finalized_data %>% filter(dataset == "Gerken_country_epid") %>%
                      pull(cleaned_data))[[1]] %>% filter(Outcome == "Epidemic") %>%
              dplyr::select(country, geometry) %>% distinct() %>% st_as_sf()
            , fill = NA, color = "dodgerblue2", linewidth = 0.5
          ) +
          coord_sf() +
          geom_sf(
            data = (finalized_data %>% filter(dataset == "Gerken_country_epid") %>%
                      pull(cleaned_data))[[1]] %>% filter(Outcome == "Inter-Epidemic Cases") %>%
              dplyr::select(country, geometry) %>% distinct() %>% st_as_sf()
            , fill = NA, color = "goldenrod2", linetype = "dashed", linewidth = 0.5
          ) +
          coord_sf() +
          geom_point(aes(x, y, colour = Seroprevalence, size = N, alpha = alpha_scaling)) +
          geom_point(
            data = (finalized_data %>% filter(dataset == "Gerken_human_cases") %>%
                      pull(cleaned_data))[[1]] %>% rename(x = Longitude, y = Latitude)
            , aes(x, y, size = Scaled_Cases)
            , shape  = 4
            , colour = "firebrick3"
          ) +
          scale_alpha_binned(range = c(0.3, 0.7)) +
          scale_colour_viridis_b()
      }
  
}
