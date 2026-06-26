### Script to examine different possible cutoff values for grouping continuous CDFs
## into discrete categories
### loads the needed fits

all.fi <- list.files("outputs/predictions_final")
all.fi <- all.fi[grepl("non-human", all.fi)]
cleaned_predictions <- all.fi
cleaned_predictions <- paste("outputs/predictions_final", cleaned_predictions, sep = "/")
tar_load(predictions_outpath)
cp <- cleaned_predictions[grepl(predictions_outpath, cleaned_predictions)]

prepared_predictions_map <-  purrr::map(seq_along(cp), .f = function(z) {
        read_parquet(cp[z]) |>
            dplyr::select(bootid, index, contains("cdf"), dist_from_lin_ord_mean, dist_from_lin_ord_max) |>
            nest(cdf_x = contains("cdf"))
    }) |>
    bind_rows()

tar_load(cdfs_outpath)
all.fi <- list.files(cdfs_outpath)
all.fi <- all.fi[grepl("non-human", all.fi)]
cleaned_predictions <- all.fi
cleaned_predictions <- paste(cdfs_outpath, cleaned_predictions, sep = "/")

cp <- cleaned_predictions[grepl(cdfs_outpath, cleaned_predictions)]
finer_grid <- seq(0, 1, by = 0.01)
full_CDF_array <- purrr::map(seq_along(cp), .f = function(z) {
  read_parquet(cp[z]) |>
    mutate(Prediction = round(Prediction, 3)) |>
    filter(Prediction %in% finer_grid)
}) |>
  bind_rows()

cutoff_tibble <- tibble(
    lwr = c(0, 0.05) |> list()
  , mid = c(0.15, 0.35) |> list()
  , upr = c(0.50, 1) |> list()
  , lwr_dl = 0.50 ## minimum density lwr for low mean epidemic
  , lwr_dh = 0.30 ## minimum density lwr for high mean epidemic
  , mid_d = 0.30 ## minimum density mid for endemic
  , upr_d = 0.05 ## minimum density upr for high mean epidemic
  , lwr_rl = 0.90 ## top 1-X for lwr for low mean epidemic
  , lwr_rh = 0.70 ## top 1-X for lwr for high mean epidemic
  , mid_r = 0.90 ## top 1-X for mid for endemic
  , upr_r = 0.80 ## top 1-X for upr for high mean epidemic
  , high_cert_cutoff = 0.80
  , mid_cert_cutoff = 0.65
  , low_cert_cutoff = 0.50
)

tar_load(Africa_covariate_set)
source("scr/get_human_density.R")

tar_load(model_data)

base5 <- c("seagreen2", "#65A369", "#AAAAAA", "orchid3", "firebrick3")
base5 <- c("deepskyblue", "blue2", "#AAAAAA", "firebrick4", "#CF8FCD")
base5 <- c("deepskyblue", "blue2", "#AAAAAA", "#F6558C", "firebrick4")
base5 <- c("#8EBAE2", "#317ABD", "#AAAAAA", "#F6558C", "#FF7C80")
base5 <- c("#8EBAE2", "#317ABD", "#AAAAAA", "#FFA3A5", "#B60407")
base5 <- c("#8EBAE2", "#317ABD", "#AAAAAA", "#B60407", "#FFA3A5")

predicted_clusters <- predict_clusters(
    preds         = full_CDF_array[, 1:3]
  , dat           = Africa_covariate_set
  , cutoff_tibble = cutoff_tibble
  , color_vec     = base5
  )

ggsave(filename = "tout/temp_map3.png", width = 10, height = 9, plot = predicted_clusters$gg.raw)


lwr <- cutoff_tibble$lwr |> unlist()
mid <- cutoff_tibble$mid |> unlist()
upr <- cutoff_tibble$upr |> unlist()
lwr_dl <- cutoff_tibble$lwr_dl
lwr_dh <- cutoff_tibble$lwr_dh
mid_d <- cutoff_tibble$mid_d
upr_d <- cutoff_tibble$upr_d
lwr_rl <- cutoff_tibble$lwr_rl
lwr_rh <- cutoff_tibble$lwr_rh
mid_r <- cutoff_tibble$mid_r
upr_r <- cutoff_tibble$upr_r
high_cert_cutoff <- cutoff_tibble$high_cert_cutoff
mid_cert_cutoff <- cutoff_tibble$mid_cert_cutoff
low_cert_cutoff <- cutoff_tibble$low_cert_cutoff

lwr_dens <- preds |>
    group_by(index) |>
    filter(Prediction == lwr[2]) |>
    dplyr::select(-Prediction) |>
    ungroup() |>
    mutate(density = "lwr", .after = "index")

tgg <- ggplot(lwr_dens, aes(x = `0`)) +
    geom_histogram(bins = 30) +
    xlab("Lower Density")

ggsave(filename = "tout/temp_clust1.png", width = 5, height = 4, plot = tgg)


mid_dens <- preds |>
    group_by(index) |>
    filter(Prediction >= mid[1], Prediction <= mid[2]) |>
    filter(Prediction %in% c(min(Prediction), max(Prediction))) |>
    arrange(Prediction, .by_group = TRUE) |>
    summarize(across(matches("^\\d+$"), ~ .x[2] - .x[1])) |>
    mutate(density = "mid", .after = "index")

tgg <- ggplot(mid_dens, aes(x = `0`)) +
    geom_histogram(bins = 30) +
    xlab("Middle Density")

ggsave(filename = "tout/temp_clust2.png", width = 5, height = 4, plot = tgg)


upr_dens <- preds |>
    group_by(index) |>
    filter(Prediction >= upr[1], Prediction <= upr[2]) |>
    filter(Prediction %in% c(min(Prediction), max(Prediction))) |>
    arrange(Prediction, .by_group = TRUE) |>
    summarize(across(matches("^\\d+$"), ~ .x[2] - .x[1])) |>
    mutate(density = "upr", .after = "index")

tgg <- ggplot(upr_dens, aes(x = `0`)) +
    geom_histogram(bins = 30) +
    xlab("Upper Density")

ggsave(filename = "tout/temp_clust3.png", width = 5, height = 4, plot = tgg)


  color_vec <- c("seagreen2", "#65A369", "#AAAAAA", "orchid3", "firebrick3")
  color_vec <- c("royalblue1", "blue4", "#AAAAAA", "firebrick3", "#a613b0")
  color_vec <- c("royalblue1", "blue4", "#AAAAAA", "#a613b0", "firebrick3")

pal_mat <- cbind(low = color_vec, med = color_vec, high = color_vec)
pal_mat[1, 2] <- colorspace::desaturate(pal_mat[1, 2], 0.5)
pal_mat[1, 3] <- colorspace::desaturate(pal_mat[1, 3], 0.8)
pal_mat[2, 2] <- colorspace::desaturate(pal_mat[1, 2], 0.5)
pal_mat[2, 3] <- colorspace::desaturate(pal_mat[1, 3], 0.8)
pal_mat[4, 2] <- colorspace::desaturate(pal_mat[4, 2], 0.5)
pal_mat[4, 3] <- colorspace::desaturate(pal_mat[4, 3], 0.8)
pal_mat[5, 2] <- colorspace::desaturate(pal_mat[5, 2], 0.5)
pal_mat[5, 3] <- colorspace::desaturate(pal_mat[5, 3], 0.8)

pal_mat[3, 1] <- colorspace::desaturate(pal_mat[3, 1], 0.6)
pal_mat[3, 2] <- colorspace::desaturate(pal_mat[3, 2], 0.6)
pal_mat[3, 3] <- colorspace::desaturate(pal_mat[3, 3], 0.6)
pal_mat[3, 1] <- colorspace::lighten(pal_mat[3, 1], 0.3)
pal_mat[3, 2] <- colorspace::lighten(pal_mat[3, 2], 0.3)
pal_mat[3, 3] <- colorspace::lighten(pal_mat[3, 3], 0.3)

rownames(pal_mat) <- cats

pal_vec <- as.vector(pal_mat)
names(pal_vec) <- as.vector(outer(cats, unc_levels, paste, sep = "_"))

  gg.1A <- ggplot(raw_preds_with_uncer, aes(lon, lat)) +
      geom_tile(aes(fill = cat_unc), colour = NA) +
      scale_fill_manual(values = pal_vec, name = "Category × uncertainty") +
      theme_minimal() +
      theme(legend.position = "none")

ggsave(filename = "tout/test_map.png", width = 10, height = 9, plot = gg.1A)
