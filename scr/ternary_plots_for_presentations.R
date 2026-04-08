tar_load(Africa_covariate_set)
tar_load(built_cdf_pdf)
tar_load(prepared_predictions_map)
predclust      <- readRDS("outputs/saved_from_sycorax/clusters_25_50_0.8_0.2_0.5_0.80_0.65.Rds")

## Figure out a 1) very high certainty pixel; 2) a very intermediate pixel; 3) a very low certainty pixel

## Endemic       -- 8203 -- predclust$predictions[[1]] %>% filter(cat_unc == "Endemic_1") %>% arrange(desc(prop_n)) 
## Intermediate  -- 14 -- predclust$predictions[[1]] %>% filter(cat_unc == "Endemic_1") %>% arrange(desc(prop_n)) 
## Low Certainty -- 227645 -- predclust$predictions[[1]] %>% arrange(prop_n)

{
  emp_cdfs <- built_cdf_pdf %>% 
    dplyr::select(bootid, cdfs) %>% 
    unnest(cdfs)
  
  raw_ids <- apply(
    emp_cdfs$raw_id_new %>% matrix()
    , 1
    , FUN = function(x) strsplit(x, "-")[[1]][1]
  ) %>% as.numeric()
  
  emp_cdfs %<>% mutate(point_id = raw_ids, .after = raw_id_new)
}
{
  smallset <- Africa_covariate_set %>% 
    group_by(index) %>% 
    dplyr::slice(1) %>% ungroup() %>%
    filter(index %in% unique(prepared_predictions_map$index)) %>%
    dplyr::select(index, lon, lat)
  
  predout <- prepared_predictions_map %>% 
    dplyr::select(bootid, index, sero_x) %>%
    unnest(sero_x) %>% left_join(
      .
      , prepared_predictions_map %>% 
        dplyr::select(bootid, index, cdf_x) %>%
        unnest(cdf_x)
    ) %>% left_join(smallset)
  
  ## Try some clustering
  for_ternary <- predout %>% mutate(
    cdf_middle  = cdf_50  - cdf_10
    , cdf_upper   = 1 - cdf_50
  ) %>% rename(cdf_lower = cdf_10) %>% dplyr::select(
    bootid, index, cdf_lower, cdf_middle, cdf_upper
  )
  
  for_ternary.b <- for_ternary %>% 
    pivot_longer(-c(bootid, index)) %>% 
    group_by(name, bootid) %>%
    arrange(value) %>%
    mutate(rank_order = seq(n())) %>%
    mutate(rank_order = rank_order / max(rank_order)) %>%
    dplyr::select(-value) %>%
    ungroup() %>%
    pivot_wider(names_from = name, values_from = rank_order)
}

tern_lab_mix <- function(A, B, C,
                         colA = "#C06C6C",  # muted red-ish
                         colB = "#5E77A8",  # muted blue-ish
                         colC = "#6AAE8A",  # muted green-ish
                         soften = 0.20,     # 0..1 blend toward bg
                         bg = "#F2F2F2") {
  
  # helper: hex -> sRGB matrix in [0,1]
  hex_to_srgb <- function(hex) {
    m <- grDevices::col2rgb(hex) / 255
    t(m) # 1x3
  }
  
  n <- length(A)
  
  # corners in sRGB
  srgbA <- hex_to_srgb(colA)
  srgbB <- hex_to_srgb(colB)
  srgbC <- hex_to_srgb(colC)
  
  # corners in Lab (D65)
  labA <- grDevices::convertColor(srgbA, from = "sRGB", to = "Lab", scale.in = 1)
  labB <- grDevices::convertColor(srgbB, from = "sRGB", to = "Lab", scale.in = 1)
  labC <- grDevices::convertColor(srgbC, from = "sRGB", to = "Lab", scale.in = 1)
  
  # weighted mix in Lab
  lab <- cbind(
    A * labA[1] + B * labB[1] + C * labC[1],
    A * labA[2] + B * labB[2] + C * labC[2],
    A * labA[3] + B * labB[3] + C * labC[3]
  )
  
  # optional soften toward neutral bg (in Lab)
  if (soften > 0) {
    lab_bg_1 <- grDevices::convertColor(hex_to_srgb(bg), from = "sRGB", to = "Lab", scale.in = 1)
    lab_bg   <- matrix(rep(lab_bg_1, each = n), nrow = n, ncol = 3, byrow = FALSE)
    lab      <- (1 - soften) * lab + soften * lab_bg
  }
  
  # back to sRGB, clip to [0,1]
  srgb <- grDevices::convertColor(lab, from = "Lab", to = "sRGB", scale.out = 1)
  srgb <- pmin(pmax(srgb, 0), 1)
  
  grDevices::rgb(srgb[, 1], srgb[, 2], srgb[, 3])
}

tern_to_xy <- function(A, B, C) {
  # vertices: A=(0,0), B=(1,0), C=(1/2, sqrt(3)/2)
  x <- B + 0.5 * C
  y <- (sqrt(3)/2) * C
  list(x = x, y = y)
}
poly_area <- function(x, y) {
  n <- length(x)
  if (n < 3) return(0)
  0.5 * abs(sum(x * y[c(2:n, 1)] - y * x[c(2:n, 1)]))
}

{
  df <- for_ternary.b %>% 
    mutate(
      cdf_upper  = cdf_upper ^ (1)
      , cdf_lower  = cdf_lower ^ (1)
      , cdf_middle = cdf_middle ^ (1)
    ) %>%
    rename(A = cdf_lower, B = cdf_middle, C = cdf_upper) %>%
    mutate(colss = tern_lab_mix(B, A, C
                                , colA = "#46ef83"
                                , colB = "#c04dbd"
                                , colC = "#bf111c"
                                , soften = -1))
  
  df2 <- df %>% filter(C > 0.40, A > 0.50)
  df2 <- df %>% filter(B > 0.80)
}

## For an empty plot just remove the geom_point() call
{
  ggtern::ggtern(
    data = df %>% filter(bootid == 1),
    mapping = ggtern::aes(x = A, y = B, z = C)  # IMPORTANT: ggtern::aes()
  ) +
    # Points colored by group (color scale is ggplot2)
    ggplot2::geom_point(
      #mapping = ggplot2::aes(color = group),  # standard aes() ok here
      ggplot2::aes(color = colss),
      size = 1.8,
      alpha = 1
    ) +
    ggplot2::scale_color_identity() +
    # Ternary axis labels
    ggplot2::labs(
      T = "Middle CDF",
      L = "Lower CDF",
      R = "Upper CDF"
    ) +
    # Clean look (ggtern theme)
    ggtern::theme_custom(
      base_size = 12,
      base_family = "",
      tern.plot.background = "white",
      tern.panel.background = "white",
      col.T = "#46ef83",
      col.L = "#c04dbd",
      col.R = "#bf111c",
      col.grid.minor = "white"
    ) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
      plot.subtitle = ggplot2::element_text(hjust = 0.5),
      # ternary grid lines
      tern.panel.grid.major = ggplot2::element_line(linewidth = 0.25),
      tern.panel.grid.minor = ggplot2::element_line(linewidth = 0.12),
      
      # triangle border + ticks
      tern.axis.line  = ggplot2::element_line(linewidth = 0.30),
      tern.axis.ticks = ggplot2::element_line(linewidth = 0.25),
      legend.box = "vertical"
    ) 
}

## For the points for a given index to show uncertainty
{
  ggtern::ggtern(
    data = df %>% filter(index == 8203),
    mapping = ggtern::aes(x = A, y = B, z = C)  # IMPORTANT: ggtern::aes()
  ) +
    # Points colored by group (color scale is ggplot2)
    ggplot2::geom_point(
      #mapping = ggplot2::aes(color = group),  # standard aes() ok here
      ggplot2::aes(color = colss),
      size = 1.8,
      alpha = 1
    ) +
    ggplot2::scale_color_identity() +
    # Ternary axis labels
    ggplot2::labs(
      T = "Middle CDF",
      L = "Lower CDF",
      R = "Upper CDF"
    ) +
    # Clean look (ggtern theme)
    ggtern::theme_custom(
      base_size = 12,
      base_family = "",
      tern.plot.background = "white",
      tern.panel.background = "white",
      col.T = "#46ef83",
      col.L = "#c04dbd",
      col.R = "#bf111c",
      col.grid.minor = "white"
    ) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
      plot.subtitle = ggplot2::element_text(hjust = 0.5),
      # ternary grid lines
      tern.panel.grid.major = ggplot2::element_line(linewidth = 0.25),
      tern.panel.grid.minor = ggplot2::element_line(linewidth = 0.12),
      
      # triangle border + ticks
      tern.axis.line  = ggplot2::element_line(linewidth = 0.30),
      tern.axis.ticks = ggplot2::element_line(linewidth = 0.25),
      legend.box = "vertical"
    ) 
}

