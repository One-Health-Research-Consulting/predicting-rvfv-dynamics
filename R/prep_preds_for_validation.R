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

prep_preds_for_validation <- function(predictions, cases, animal_cases, path_to_hexes) {
 
  region_hexes <- readRDS(path_to_hexes)[[1]]
  
  ## Bunch of cleanup / many various summaries of the cdf, many of which are not used here,
  ## but leaving them in as they are useful for exploration 
  preds <- predictions %>% 
    filter(est_type == "separated", type == "max_sep") %>%
    dplyr::select(
      lon, lat, cluster
    , dist_from_lin_max, dist_from_lin_mean
    , contains("sero_"), contains("cdf_")
    , cdf_mean, cdf_var, cdf_second_moment
    , PC1, PC2, PC3) %>%
    distinct() %>%
    rename(x = lon, y = lat) %>%
    mutate(
      value = seq(n())
    , cluster = as.factor(cluster)
    , distrat = cdf_50 / dist_from_lin_max
    , typet = ifelse(distrat < 0.06, "little", "epi")
    , typet = ifelse(distrat > 0.4, "end", typet)
    , typet = as.factor(typet)
    , var_mean_r = cdf_var / cdf_mean
    , typec = ifelse(cdf_mean > 0.24 & cdf_var < 0.06, "Endemic; High RVF", "Other")
    , typec = ifelse(cdf_mean > 0.24 & cdf_var > 0.06, "Epidemic; High RVF", typec)
    , typec = ifelse(cdf_mean < 0.20 & cdf_var > 0.06, "Epidemic; Medium RVF", typec)
    , typec = ifelse(cdf_mean < 0.10 & cdf_var > 0.03, "Epidemic; Little RVF", typec)
    , typec = ifelse(cdf_mean < 0.10 & cdf_var < 0.03, "Little RVF", typec)
    , typec = ifelse(var_mean_r < 0.16 & !(cdf_mean > 0.24 & cdf_var < 0.06), "Endemic; Less RVF", typec)
    , typec = as.factor(typec)
    )
  
  preds2 <- preds %>% 
    st_as_sf(., coords = c("x", "y"), crs = st_crs(region_hexes)) %>%
    st_join(., region_hexes, left = FALSE)
  
  ## Summarization into the hexes
  preds3 <- preds2 %>%
    group_by(shapeName) %>%
    summarize(
      dist_from_lin_max  = mean(dist_from_lin_max)
    , dist_from_lin_mean = mean(dist_from_lin_mean)
    , cdf_1              = mean(cdf_1)
    , cdf_10             = mean(cdf_10)
    , cdf_50             = mean(cdf_50)
    , cdf_80             = mean(cdf_80)
    , cdf_90             = mean(cdf_90)
    , sero_1             = mean(sero_1)
    , sero_10            = mean(sero_10)
    , sero_50            = mean(sero_50)
    , sero_80            = mean(sero_80)
    , sero_90            = mean(sero_90)
    , cdf_mean           = mean(cdf_mean)
    , cdf_var            = mean(cdf_var)
    , cdf_second_moment  = mean(cdf_second_moment)
    , var_mean_r         = mean(var_mean_r)
    , dist_from_lin_sd   = sd(dist_from_lin_max)
    , PC1                = mean(PC1)
    , PC2                = mean(PC2)
    , PC3                = mean(PC3)
    , typet              = get_mode(typet)
    , typec              = get_mode(typec)
    , cluster            = get_mode(cluster)
    )
  
  ## Some cleanup of the case data
  cases %<>% 
    dplyr::select(Cases, Scaled_Cases, Latitude, Longitude) %>%
    mutate(Cases = as.numeric(Cases)) %>%
    rename(x = Longitude, y = Latitude) %>%
    mutate(index = seq(n()))
  
  cases2 <- cases %>% 
    st_as_sf(., coords = c("x", "y"), crs = st_crs(region_hexes)) %>%
    st_join(., region_hexes, left = FALSE)
  
  ## Summarization into the hexes
  cases3 <- cases2 %>%
    group_by(shapeName) %>%
    summarize(
      cases  = sum(Cases, na.rm = T)
    , scases = sum(Scaled_Cases)
    ) %>% mutate(presence = ifelse(cases > 0, 1, 0))
  
  ## And animal cases
  cases_a <- animal_cases %>% 
    group_by(longitude, latitude) %>% 
    summarize(total_cases = sum(cases), n_outbreak  = n()) %>%
    rename(x = longitude, y = latitude) %>%
    mutate(aindex = seq(n()))
  
  cases_a2 <- cases_a %>% 
    st_as_sf(., coords = c("x", "y"), crs = st_crs(region_hexes)) %>%
    st_join(., region_hexes, left = FALSE)
  
  ## Summarization into the hexes
  cases_a3 <- cases_a2 %>%
    group_by(shapeName) %>%
    summarize(total_animal_cases = sum(total_cases), n_animal_outbreak  = n()) %>% 
    mutate(animal_presence = ifelse(n_animal_outbreak > 0, 1, 0))
  
  ## Joining
  df_hex <- region_hexes %>% 
    left_join(., preds3 %>% as.data.frame() %>% dplyr::select(-geometry)) %>%
    left_join(., cases3 %>% as.data.frame() %>% dplyr::select(-geometry)) %>%
    left_join(., cases_a3 %>% as.data.frame() %>% dplyr::select(-geometry))
  
  return(
    tibble(
      df_hex   = df_hex %>% list()
    , preds    = preds  %>% list()
    , preds2   = preds2 %>% list()
    , cases    = cases  %>% list()
    , cases2   = cases2 %>% list()
    , cases_a  = cases_a  %>% list()
    , cases_a2 = cases_a2 %>% list()
    )
  )
   
}

get_mode <- function(x) {
  ## Create a frequency table
  tbl <- table(x)
  ## Find the name of the element with the maximum count
  mode_val <- names(which.max(tbl))
  ## Ensure the result is returned as a factor if the input was a factor
  if (is.factor(x)) {
    return(factor(mode_val, levels = levels(x)))
  } else {
    return(mode_val)
  }
}
