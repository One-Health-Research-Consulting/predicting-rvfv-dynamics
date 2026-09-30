#' Determine clusters from all of the predictions
#'
#'
#' @title predict_clusters

#' @param preds prepared_predictions_map
#' @param dat Africa_covariate_set
#' @param fitting
#' @param color_vec
#' @return tibble of predictions and a map
#' @author Morgan Kain
#' @export

predict_clusters <- function(preds, dat, cutoff_tibble, color_vec) {

  ## !!! For information on all of the parameters see build_cutoff_tibbles.R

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
  mid_dens <- preds |>
    group_by(index) |>
    filter(Prediction >= mid[1], Prediction <= mid[2]) |>
    filter(Prediction %in% c(min(Prediction), max(Prediction))) |>
    arrange(Prediction, .by_group = TRUE) |>
    summarize(across(matches("^\\d+$"), ~ .x[2] - .x[1])) |>
    mutate(density = "mid", .after = "index")
  upr_dens <- preds |>
    group_by(index) |>
    filter(Prediction >= upr[1], Prediction <= upr[2]) |>
    filter(Prediction %in% c(min(Prediction), max(Prediction))) |>
    arrange(Prediction, .by_group = TRUE) |>
    summarize(across(matches("^\\d+$"), ~ .x[2] - .x[1])) |>
    mutate(density = "upr", .after = "index")

  lwr_dens_rank <- lwr_dens |>
    mutate(across(matches("^\\d+$"), rank)) |>
    mutate(across(matches("^\\d+$"), ~. / n()))
  mid_dens_rank <- mid_dens |>
    mutate(across(matches("^\\d+$"), rank)) |>
    mutate(across(matches("^\\d+$"), ~. / n()))
  upr_dens_rank <- upr_dens |>
    mutate(across(matches("^\\d+$"), rank)) |>
    mutate(across(matches("^\\d+$"), ~. / n()))

  ## Just extract out the lat lon for each index
  smallset <- dat |>
    group_by(index) |>
    dplyr::slice(1) |>
    ungroup() |>
    filter(index %in% unique(preds$index)) |>
    dplyr::select(index, lon, lat)

  bootnames   <- names(preds)[-c(1:2)]
  all_indices <- tibble(index = unique(preds$index))
  breaks      <- seq(0, 1, by = 0.025)

  ## loop over the bootstraps to get the groupings
  ## NOTE: Specific criteria used here
  predicted_clusters <- purrr::map(
    seq_along(bootnames)
 , .f = function(i) {
   
   #tfname <- paste0("outputs/predicted_groups/preds_wider_", bootnames[i], ".Rds")
   tfname <- paste0("outputs/predicted_groups/preds_", bootnames[i], ".Rds")
   if (file.exists(tfname)) return(tfname)
   print(i)

    convert_to_disc_pdf <- preds |>
      dplyr::select(index, Prediction, !!bootnames[i]) |>
      rename(x = Prediction, cdf = !!bootnames[i]) |>
      group_by(index) |>
      do({
        cdf_at_breaks <- approx(.$x, .$cdf, xout = breaks, rule = 2)$y
        tibble(
            model = bootnames[i]
          , x_left = breaks[-length(breaks)]
          , x_right = breaks[-1]
          , x_mid = (breaks[-length(breaks)] + breaks[-1]) / 2
          , pdf = diff(cdf_at_breaks) / diff(breaks)
        )
      }) |>
      ungroup() |>
      dplyr::select(index, x_mid, pdf)

    mode_at_0 <- convert_to_disc_pdf |>
      group_by(index) |>
      filter(pdf == max(pdf)) |>
      ungroup() |>
      mutate(mode_at_0 = ifelse(x_mid == min(x_mid), 1, 0)) |>
      dplyr::select(index, mode_at_0)

    raw_groups <- lwr_dens |>
      dplyr::select(index, density, !!bootnames[i]) |>
      rbind(
        mid_dens |>
        dplyr::select(index, density, !!bootnames[i])) |>
      rbind(
        upr_dens |>
        dplyr::select(index, density, !!bootnames[i])) |>
      group_by(index) |>
      pivot_wider(names_from = density, values_from = !!bootnames[i]) |>
      left_join(mode_at_0) |>
      mutate(
        grouping = ifelse(mid >= mid_d & mode_at_0 == 0, 4, ifelse(mid >= mid_d & mode_at_0 != 0, 3, 5)) ## Endemic or Intermediate
      , grouping = ifelse(mid < mid_d & lwr >= lwr_dl & upr <= upr_d, 1, grouping) ## Epidemic-Low
      , grouping = ifelse(mid < mid_d & lwr >= lwr_dh & upr >= upr_d, 2, grouping) ## Epidemic-High
      ) |>
      dplyr::select(-c(lwr, mid, upr)) |>
      ungroup() |>
      mutate(grouping = factor(grouping, levels = c(1, 2, 3, 4, 5))) |>
      mutate(bootid = bootnames[i], .before = 1)

    rank_groups <- lwr_dens_rank |>
      dplyr::select(index, density, !!bootnames[i]) |>
      rbind(
        mid_dens_rank |>
        dplyr::select(index, density, !!bootnames[i])) |>
      rbind(
        upr_dens_rank |>
        dplyr::select(index, density, !!bootnames[i])) |>
      group_by(index) |>
      pivot_wider(names_from = density, values_from = !!bootnames[i]) |>
      left_join(mode_at_0) |>
      mutate(
        grouping = ifelse(mid >= mid_r & mode_at_0 == 0, 4, ifelse(mid >= mid_r & mode_at_0 != 0, 3, 5)) ## Endemic or Intermediate
      , grouping = ifelse(mid < mid_r & lwr >= lwr_rl & upr <= upr_r, 1, grouping) ## Epidemic-Low
      , grouping = ifelse(mid < mid_r & lwr >= lwr_rh & upr >= upr_r, 2, grouping) ## Epidemic-High
      ) |>
      dplyr::select(-c(lwr, mid, upr)) |>
      ungroup() |>
      mutate(grouping = factor(grouping, levels = c(1, 2, 3, 4, 5))) |>
      mutate(bootid = bootnames[i], .before = 1)

      aaa <- tibble(
        bootid      = bootnames[i]
      , raw_groups  = raw_groups  |> left_join(smallset) |> list()
      , rank_groups = rank_groups |> left_join(smallset) |> list())
      
      saveRDS(aaa, tfname)
      
      tfname

  }) |>
    unlist()
  
  predicted_clusters <- purrr::map(predicted_clusters, .f = function(x) {
    readRDS(x)
  }) |> bind_rows()

  nboot <- nrow(predicted_clusters)

  cats       <- c("Endemic-Strong", "Endemic", "Uncertain", "Epidemic-Low", "Epidemic-High")
  unc_levels <- c("1", "2", "3")

  raw_preds_with_uncer <- predicted_clusters |>
    dplyr::select(raw_groups) |>
    unnest(raw_groups) |>
    group_by(index, grouping) |>
    summarize(nn = n()) |>
    ungroup() |>
    group_by(index) |>
    mutate(prop_n = nn / nboot) |>
    filter(prop_n == max(prop_n)) |>
    left_join(smallset) |>
    mutate(
      cert_level = ifelse(prop_n >= high_cert_cutoff, 1, 2)
    , cert_level = ifelse(prop_n <= mid_cert_cutoff, 3, cert_level)
    , cert_level = ifelse(prop_n < low_cert_cutoff, 4, cert_level)
    ) |>
    ungroup() |>
    mutate(grouping = ifelse(cert_level == 4, 5, grouping)) |>
    mutate(
      grouping = plyr::mapvalues(
        grouping
      , from = c(1, 2, 3, 4, 5)
      , to   = c("Epidemic-Low", "Epidemic-High", "Endemic", "Endemic-Strong", "Uncertain")
      ) |>
      factor(levels = c("Epidemic-Low", "Epidemic-High", "Endemic", "Endemic-Strong", "Uncertain"))) |>
    mutate(cat_unc = interaction(grouping, cert_level, sep = "_"))

  rank_preds_with_uncer <- predicted_clusters |>
    dplyr::select(rank_groups) |>
    unnest(rank_groups) |>
    group_by(index, grouping) |>
    summarize(nn = n()) |>
    ungroup() |>
    group_by(index) |>
    mutate(prop_n = nn / nboot) |>
    filter(prop_n == max(prop_n)) |>
    left_join(smallset) |>
    mutate(
      cert_level = ifelse(prop_n >= high_cert_cutoff, 1, 2)
    , cert_level = ifelse(prop_n <= mid_cert_cutoff, 3, cert_level)
    , cert_level = ifelse(prop_n < low_cert_cutoff, 4, cert_level)
    ) |>
    ungroup() |>
    mutate(grouping = ifelse(cert_level == 4, 5, grouping)) |>
    mutate(
      grouping = plyr::mapvalues(
        grouping
      , from = c(1, 2, 3, 4, 5)
      , to   = c("Epidemic-Low", "Epidemic-High", "Endemic", "Endemic-Strong", "Uncertain")
      ) |>
      factor(levels = c("Epidemic-Low", "Epidemic-High", "Endemic", "Endemic-Strong", "Uncertain"))) |>
    mutate(cat_unc = interaction(grouping, cert_level, sep = "_"))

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

  pal_vec        <- as.vector(pal_mat)
  names(pal_vec) <- as.vector(outer(cats, unc_levels, paste, sep = "_"))

  legend_df <- pal_mat |>
    as.data.frame() |>
    tibble::rownames_to_column("Category") |>
    pivot_longer(-Category, names_to = "Uncertainty", values_to = "Color") |>
    mutate(Uncertainty = factor(Uncertainty, levels = c("low", "med", "high")))

  gg.2 <- ggplot(legend_df, aes(x = Uncertainty, y = Category, fill = Color)) +
    geom_tile() +
    scale_fill_identity() +
    labs(x = "Uncertainty", y = "Category") +
    theme_minimal() +
    ylab("Transmission Regime")

  gg.1A <- ggplot(raw_preds_with_uncer, aes(lon, lat)) +
      geom_tile(aes(fill = cat_unc), colour = NA) +
      scale_fill_manual(values = pal_vec, name = "Category × uncertainty") +
      theme_minimal() +
      theme(legend.position = "none")

  gg.1B <- ggplot(rank_preds_with_uncer, aes(lon, lat)) +
      geom_tile(aes(fill = cat_unc), colour = NA) +
      scale_fill_manual(values = pal_vec, name = "Category × uncertainty") +
      theme_minimal() +
      theme(legend.position = "none")

    tibble(
      raw_preds_with_uncer  = raw_preds_with_uncer |> list()
    , rank_preds_with_uncer = rank_preds_with_uncer |> list()
    , gg.legend             = gg.2 |> list()
    , gg.raw                = gg.1A |> list()
    , gg.rank               = gg.1B |> list()
    )

}

## Function for just plotting used for just supplemental figures (see scr/Figure_SXX.R)
predict_clusters_just_plot <- function(preds, aoa) {

  preds <- preds |> left_join(aoa |> dplyr::select(index, aoa_flag))

  ## Build the color pallete
  base5      <- c("seagreen2", "#65A369", "#AA718E", "orchid3", "firebrick3")
  cats       <- c("Endemic", "Intermediate-Endemic", "Intermediate-Epidemic", "Epidemic - Low", "Epidemic - High")
  unc_levels <- c("1", "2", "3")

  pal_mat       <- cbind(low  = base5, med = base5, high = base5)
  pal_mat[1, 2] <- colorspace::desaturate(pal_mat[1, 2], 0.5)
  pal_mat[1, 3] <- colorspace::desaturate(pal_mat[1, 3], 0.8)
  pal_mat[4, 2] <- colorspace::desaturate(pal_mat[4, 2], 0.5)
  pal_mat[4, 3] <- colorspace::desaturate(pal_mat[4, 3], 0.8)
  pal_mat[5, 2] <- colorspace::desaturate(pal_mat[5, 2], 0.5)
  pal_mat[5, 3] <- colorspace::desaturate(pal_mat[5, 3], 0.8)

  pal_mat[2, 1] <- colorspace::desaturate(pal_mat[2, 1], 0.8)
  pal_mat[2, 2] <- colorspace::desaturate(pal_mat[2, 2], 0.8)
  pal_mat[2, 3] <- colorspace::desaturate(pal_mat[2, 3], 0.8)
  pal_mat[3, 1] <- colorspace::desaturate(pal_mat[3, 1], 0.6)
  pal_mat[3, 2] <- colorspace::desaturate(pal_mat[3, 2], 0.6)
  pal_mat[3, 3] <- colorspace::desaturate(pal_mat[3, 3], 0.6)

  pal_mat[2, 1] <- colorspace::lighten(pal_mat[2, 1], 0.3)
  pal_mat[2, 2] <- colorspace::lighten(pal_mat[2, 2], 0.3)
  pal_mat[2, 3] <- colorspace::lighten(pal_mat[2, 3], 0.3)
  pal_mat[3, 1] <- colorspace::lighten(pal_mat[3, 1], 0.3)
  pal_mat[3, 2] <- colorspace::lighten(pal_mat[3, 2], 0.3)
  pal_mat[3, 3] <- colorspace::lighten(pal_mat[3, 3], 0.3)

  rownames(pal_mat) <- cats

  pal_vec        <- as.vector(pal_mat)
  names(pal_vec) <- as.vector(outer(cats, unc_levels, paste, sep = "_"))

  legend_df <- pal_mat |>
    as.data.frame() |>
    tibble::rownames_to_column("Category") |>
    pivot_longer(-Category, names_to = "Uncertainty", values_to = "Color") |>
    mutate(Uncertainty = factor(Uncertainty, levels = c("low", "med", "high")))

  gg.2 <- ggplot(legend_df, aes(x = Uncertainty, y = Category, fill = Color)) +
    geom_tile() +
    scale_fill_identity() +
    labs(x = "Uncertainty", y = "Category") +
    theme_minimal() +
    ylab("Transmission Regime")

  preds <- preds |>
    mutate(
      cat_unc = as.character(cat_unc)
    , aoa_flag = as.character(aoa_flag)
    , cat_unc = ifelse(aoa_flag == 0, "Outside of AOA", cat_unc))

  pal_vec2 <- c(pal_vec, c("Outside of AOA" = "#000000"))

  gg.1 <- ggplot(preds, aes(lon, lat)) +
      geom_tile(aes(fill = cat_unc), colour = NA) +
      scale_fill_manual(values = pal_vec2, name = "Category × uncertainty") +
      theme_minimal() +
      theme(legend.position = "none") +
      xlab("Longitude") + ylab("Latitude")

    tibble(
        map.gg      = gg.1 |> list()
      , legend.gg   = gg.2 |> list()
    )

}


#' Wrapper to pre-calculate a large series of options for different cutoffs for exploration
#'
#'
#' @title predict_clusters_with_cutoff_variety

#' @param preds prepared_predictions_map
#' @param dat Africa_covariate_set
#' @param cutoff_tibble variety of possbile cutoffs
#' @param color_vec
#' @param save_path
#' @return tibble of predictions and a map
#' @author Morgan Kain
#' @export
#'

predict_clusters_with_cutoff_variety <- function(preds, dat, cutoff_tibble, save_path, overwrite) {

  ## filename encodes which parameter is being swept and its position in that sweep
  save_filename <- paste0(
    save_path, "sweep_", cutoff_tibble$param_name
  , "_", sprintf("%03d", cutoff_tibble$param_index), ".parquet"
  )

  ## Check if saved file exists and not overwrite
  if (file.exists(save_filename) && !overwrite) {
      message("file already exists and can be loaded, skipping processing")
      return(save_filename)
  }

  ## find lower cutoff
  lower_cut <- unique(preds$Prediction)[which(unique(preds$Prediction) >= cutoff_tibble$lwr.u)[1]]

  lwr_dens <- preds |>
    group_by(index) |>
    filter(Prediction == lower_cut) |>
    dplyr::select(-Prediction) |>
    ungroup() |>
    mutate(density = "lwr", .after = "index")

  mid_dens <- preds |>
    group_by(index) |>
    filter(Prediction >= cutoff_tibble$mid.l, Prediction <= cutoff_tibble$mid.u) |>
    filter(Prediction %in% c(min(Prediction), max(Prediction))) |>
    arrange(Prediction, .by_group = TRUE) |>
    summarize(across(matches("^\\d+$"), ~ .x[2] - .x[1])) |>
    mutate(density = "mid", .after = "index")

  upr_dens <- preds |>
    group_by(index) |>
    filter(Prediction >= cutoff_tibble$upr.l, Prediction <= cutoff_tibble$upr.u) |>
    filter(Prediction %in% c(min(Prediction), max(Prediction))) |>
    arrange(Prediction, .by_group = TRUE) |>
    summarize(across(matches("^\\d+$"), ~ .x[2] - .x[1])) |>
    mutate(density = "upr", .after = "index")

  ## Just extract out the lat lon for each index
  smallset <- dat |>
    group_by(index) |>
    dplyr::slice(1) |>
    ungroup() |>
    filter(index %in% unique(preds$index)) |>
    dplyr::select(index, lon, lat)

  bootnames   <- names(preds)[-c(1:2)]
  all_indices <- tibble(index = unique(preds$index))
  breaks      <- seq(0, 1, by = 0.025)

  ## loop over the bootstraps to get the groupings
  ## NOTE: Specific criteria used here
  predicted_clusters <- purrr::map(seq_along(bootnames), .f = function(i) {

    convert_to_disc_pdf <- preds |>
      dplyr::select(index, Prediction, !!bootnames[i]) |>
      rename(x = Prediction, cdf = !!bootnames[i]) |>
      group_by(index) |>
      do({
        cdf_at_breaks <- approx(.$x, .$cdf, xout = breaks, rule = 2)$y
        tibble(
            model = bootnames[i]
          , x_left = breaks[-length(breaks)]
          , x_right = breaks[-1]
          , x_mid = (breaks[-length(breaks)] + breaks[-1]) / 2
          , pdf = diff(cdf_at_breaks) / diff(breaks)
        )
      }) |>
      ungroup() |>
      dplyr::select(index, x_mid, pdf)

    mode_at_0 <- convert_to_disc_pdf |>
      group_by(index) |>
      filter(pdf == max(pdf)) |>
      ungroup() |>
      mutate(mode_at_0 = ifelse(x_mid == min(x_mid), 1, 0)) |>
      dplyr::select(index, mode_at_0)

    raw_groups <- lwr_dens |>
      dplyr::select(index, density, !!bootnames[i]) |>
      rbind(
        mid_dens |>
        dplyr::select(index, density, !!bootnames[i])) |>
      rbind(
        upr_dens |>
        dplyr::select(index, density, !!bootnames[i])) |>
      group_by(index) |>
      pivot_wider(names_from = density, values_from = !!bootnames[i]) |>
      left_join(mode_at_0) |>
      mutate(
        grouping = ifelse(mid >= cutoff_tibble$mid_d & mode_at_0 == 0, 4, ifelse(mid >= cutoff_tibble$mid_d & mode_at_0 != 0, 3, 5)) ## Endemic or Intermediate
      , grouping = ifelse(mid < cutoff_tibble$mid_d & lwr >= cutoff_tibble$lwr_dl & upr <= cutoff_tibble$upr_d, 1, grouping) ## Epidemic-Low
      , grouping = ifelse(mid < cutoff_tibble$mid_d & lwr >= cutoff_tibble$lwr_dh & upr >= cutoff_tibble$upr_d, 2, grouping) ## Epidemic-High
      ) |>
      dplyr::select(-c(lwr, mid, upr)) |>
      ungroup() |>
      mutate(grouping = factor(grouping, levels = c(1, 2, 3, 4, 5))) |>
      mutate(bootid = bootnames[i], .before = 1)

      tibble(
        bootid      = bootnames[i]
      , raw_groups  = raw_groups  |> left_join(smallset) |> list()
      )

  }) |>
    bind_rows()

  nboot <- nrow(predicted_clusters)

  cats       <- c("Endemic-Strong", "Endemic", "Intermediate", "Epidemic-Low", "Epidemic-High")
  unc_levels <- c("1", "2", "3")

  predicted_clusters <- predicted_clusters |>
    dplyr::select(raw_groups) |>
    unnest(raw_groups) |>
    mutate(
      grouping = plyr::mapvalues(
        grouping
        , from = c(1, 2, 3, 4, 5)
        , to   = c("Epidemic-Low", "Epidemic-High", "Endemic-Low", "Endemic-High", "Intermediate")
      ) |>
        factor(levels = c("Epidemic-Low", "Epidemic-High", "Endemic-Low", "Endemic-High", "Intermediate"))) |>
    dplyr::select(index, grouping, lon, lat)

  write_parquet(predicted_clusters, save_filename, compression = "gzip", compression_level = 5)

  save_filename

}

## Helper function to build the set of cutoff options via 1D sweeps.
## For each parameter in turn, num_fits_per_param evenly-spaced values are generated
## across its full range while all other parameters are held at their reference values.
build_cutoff_grid <- function(num_fits_per_param) {

  ref_vals <- c(
    lwr.u  = 0.05, mid.l  = 0.15, mid.u  = 0.35, upr.l  = 0.50
  , lwr_dl = 0.50, lwr_dh = 0.30, mid_d  = 0.30, upr_d  = 0.05
  )

  lower <- c(
    lwr.u  = 0.01, mid.l  = 0.08, mid.u  = 0.25, upr.l  = 0.40
  , lwr_dl = 0.35, lwr_dh = 0.20, mid_d  = 0.20, upr_d  = 0.02
  )

  upper <- c(
    lwr.u  = 0.10, mid.l  = 0.20, mid.u  = 0.52, upr.l  = 0.70
  , lwr_dl = 0.65, lwr_dh = 0.425, mid_d  = 0.425, upr_d  = 0.10
  )

  params <- names(ref_vals)

  ref_row <- as_tibble(as.list(ref_vals)) |>
    mutate(param_name = "reference", param_index = 0L, lwr.l = 0, upr.u = 1, .before = 1)

  sweep_rows <- purrr::map(params, function(p) {
    sweep_vals    <- seq(lower[p], upper[p], length.out = num_fits_per_param)
    base_mat      <- matrix(ref_vals, nrow = num_fits_per_param, ncol = length(ref_vals), byrow = TRUE)
    colnames(base_mat) <- names(ref_vals)
    base_mat[, p] <- sweep_vals

    as_tibble(base_mat) |>
      mutate(
        param_name  = p
      , param_index = seq_len(n())
      , lwr.l       = 0
      , upr.u       = 1
      , .before     = 1
      )
  }) |>
  bind_rows()

  bind_rows(ref_row, sweep_rows) |>
  mutate(cutval_index = seq_len(n()) - 1L)

}
