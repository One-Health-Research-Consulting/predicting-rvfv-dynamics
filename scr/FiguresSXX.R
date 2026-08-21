## Load saved figures from computation elsewhere

validation_figures <- readRDS("outputs/saved_from_sycorax/validation_figures.Rds")
cdf_mean_var_plot <- readRDS("outputs/saved_from_sycorax/cdf_mean_var_plot.Rds")
aoa_envelope <- readRDS("outputs/saved_from_sycorax/aoa_envelope.Rds")
prepped_preds <- readRDS("outputs/saved_from_sycorax/prepped_preds.Rds")
validation_lms <- readRDS("outputs/saved_from_sycorax/validation_lms.Rds")
variable_importance <- readRDS("outputs/saved_from_sycorax/variable_importance.Rds")
variable_importance_among <- readRDS("outputs/saved_from_sycorax/variable_importance_among.Rds")
predicted_clusters.preds <- readRDS("outputs/saved_from_sycorax/clusters_25_50_0.8_0.2_0.5_0.80_0.65.Rds")

## Validation Figures
validation_figures$gg.contour_with_cases[[1]]
validation_figures$gg.map_with_sero[[1]]
validation_figures$gg.contour_with_sero[[1]]

## Mean vs Varaince for CDFs for empirical data -- join together manually in an Keynote
cdf_mean_var_plot$gg.1[[1]]
cdf_mean_var_plot$gg.2[[1]]
cdf_mean_var_plot$gg.3[[1]]
cdf_mean_var_plot$gg.4[[1]]

## AOA map
aoa_envelope %>% mutate(aoa_flag = as.factor(aoa_flag)) %>% {
  ggplot(.) + 
    geom_tile(aes(lon, lat, fill = aoa_flag)) +
    geom_sf(data = africa_map, fill = NA, color = "black", size = 0.1) +
    scale_y_continuous(limits = c(-37, 38)) +
    scale_fill_manual(values = c("firebrick3", "dodgerblue2"), labels = c("Out of AOA", "In AOA"),
                      name = "Area of
Applicability") + xlab("Longitude") + ylab("Latitude")
  }

## Variable Importance
vi.top <- variable_importance$top_variables_vip %>% 
  bind_rows() %>% 
  group_by(Variable) %>%
  summarize(Importance = mean(Importance)) %>%
  arrange(desc(Importance))
  
## Variable Importance plots
variable_importance_among$vi_gg[[1]]
variable_importance_among$pdp_rf_gg[[1]] 

## Details on linear models
validation_lms$glm.hcases[[1]]
validation_lms$glm.acases[[1]]
validation_lms$glm.human_sero[[1]]

## Predictions with AOA
preds_with_masking <- predict_clusters_just_plot(preds = predicted_clusters.preds$predictions[[1]], aoa = aoa_envelope)

preds_with_masking$map.gg[[1]] + 
  scale_y_continuous(limits = c(7, 11)) +
  scale_x_continuous(limits = c(15, 23))



