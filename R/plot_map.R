#' Plot map of predictions
#'
#'
#' @title plot_map

#' @param preds predicted distance of cdfs to the cdf clusters from the fitted dataset
#' @param aoa Area of applicability envelope
#' @param dat Data used to fit the model
#' @param cov_levels Covariate leves of Species and Outbreak_Numeric to use for plotting
#' @return Figure
#' @author Morgan Kain
#' @export

plot_map <- function(preds, aoa, dat, cov_levels) {
  
preds1 <- preds$pred_map %>%
  filter(Species == cov_levels["Species"], Outbreak_Numeric == cov_levels["Outbreak_Numeric"]) %>%
  left_join(., aoa %>% dplyr::select(point_id, Method, aoa_flag))

preds2 <- preds$pred_map_clust_dist %>%
  filter(Species == cov_levels["Species"], Outbreak_Numeric == cov_levels["Outbreak_Numeric"]) %>%
  left_join(., aoa %>% dplyr::select(point_id, Method, aoa_flag))

predmapA <- preds1 %>%
  mutate(
    cluster   = as.factor(cluster)
  , sing_dist = plogis((sing_dist - 0.5) * 5)
  , sing_dist = ifelse(aoa_flag == 0, 0, sing_dist)
) %>% {
  ggplot(., aes(lon, lat, fill = cluster)) + 
    geom_tile(aes(alpha = sing_dist)) +
    scale_fill_brewer(palette = "Dark2", name = "Predicted Cluster") +
    scale_alpha_continuous(name = "Scaled
Confidence") +
    geom_point(
      data = dat, aes(x = lon, y = lat, fill = NULL)
    , size = 1, alpha = 0.2
    ) +
    coord_fixed() +
    theme_minimal() 
}

predmapB <- preds1 %>% mutate(
  sing_dist = ifelse(aoa_flag == 0, 0, sing_dist)
) %>% {
    ggplot(., aes(lon, lat, fill = dist_from_lin_max)) + 
      geom_tile(aes(alpha = sing_dist)) +
      scale_fill_viridis_b(
        name = "Distance from Linear"
      , breaks = seq(0.15, 0.85, by = 0.05)) +
      geom_point(
        data = dat, aes(x = lon, y = lat, fill = NULL)
      , size = 1, alpha = 0.1
      ) +
      coord_fixed() +
      theme_minimal() 
  }

predmapC <- preds1 %>% mutate(
  sing_dist = ifelse(aoa_flag == 0, 0, sing_dist)
) %>% {
    ggplot(., aes(lon, lat, fill = dist_from_lin_mean)) + 
      geom_tile(aes(alpha = sing_dist)) +
      scale_fill_viridis_b(
        name = "Distance from Linear"
      , breaks = seq(0.10, 0.50, by = 0.05)) +
      geom_point(
        data = dat, aes(x = lon, y = lat, fill = NULL)
        , size = 1, alpha = 0.1
      ) +
      coord_fixed() +
      theme_minimal() 
  }

predmapD <- preds2 %>% 
  mutate(
    clust = plyr::mapvalues(clust, from = c(
      5, 2, 1, 3, 4, 6, 7
    ), to = c(
      "Little", "Epi", "Epi", "Epi", "End-Weak", "End-Strong", "End-Strong"
    ))
  ) %>% {
    ggplot(., aes(lon, lat, fill = clust)) + 
      geom_tile(aes(alpha = rel_dist_to_second)) +
      scale_fill_manual(values = c("seagreen4", "orange2", "dodgerblue3", "firebrick2")
                        , name = "Regime") +
      scale_alpha_continuous(name = "Scaled
Confidence") +
      geom_point(
        data = dat, aes(x = lon, y = lat, fill = NULL)
      , size = 1, alpha = 0.1
      ) +
      coord_fixed() +
      theme_minimal() 
  }

return(
  tibble(
    map_clustersA  = predmapA %>% list()
  , map_clustersB  = predmapD %>% list()
  , map_lin_max    = predmapB %>% list()
  , map_lin_mean   = predmapC %>% list()
  )
)
  
}

