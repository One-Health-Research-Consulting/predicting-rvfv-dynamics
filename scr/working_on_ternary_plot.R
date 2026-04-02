## To make ternary plots:
## 1) Start in "working_on_boot_comparisons.R", then once for_ternary is made
## 2) shift to here and in grouping_misc_work.R

set.seed(1)

# install.packages("colorspace")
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

# 1) map ternary (A,B,C) to 2D (x,y) in an equilateral triangle
tern_to_xy <- function(A, B, C) {
  # vertices: A=(0,0), B=(1,0), C=(1/2, sqrt(3)/2)
  x <- B + 0.5 * C
  y <- (sqrt(3)/2) * C
  list(x = x, y = y)
}

# 2) polygon area (shoelace) given hull vertices ordered
poly_area <- function(x, y) {
  n <- length(x)
  if (n < 3) return(0)
  0.5 * abs(sum(x * y[c(2:n, 1)] - y * x[c(2:n, 1)]))
}

for_ternary.b <- for_ternary %>% 
  pivot_longer(-c(bootid, index)) %>% 
  group_by(name, bootid) %>%
  arrange(value) %>%
  mutate(rank_order = seq(n())) %>%
  mutate(rank_order = rank_order / max(rank_order)) %>%
  dplyr::select(-value) %>%
  ungroup() %>%
  pivot_wider(names_from = name, values_from = rank_order)

for_ternary.uncert <- for_ternary.b %>%
  group_by(index) %>%
  summarise(
    n_boot = dplyr::n()
  , n_unique = dplyr::n_distinct(paste(round(cdf_upper, 10), round(cdf_middle, 10), round(cdf_lower, 10)))
  , hull_area = {
      xy <- tern_to_xy(cdf_upper, cdf_middle, cdf_lower)
      if (length(xy$x) < 3) 0 else {
        h <- grDevices::chull(xy$x, xy$y)
        poly_area(xy$x[h], xy$y[h])
      }
    },
    .groups = "drop"
  ) %>%
  mutate(
    area_rank = dplyr::percent_rank(hull_area)
  , most_uncertain = area_rank >= 0.80
  , least_uncertain = area_rank <= 0.20
  )

for_ternary.uncert <- for_ternary.b %>%
  group_by(index) %>%
  summarise(
    var_A = var(cdf_upper),
    var_B = var(cdf_lower),
    var_C = var(cdf_middle),
    total_var = var_A + var_B + var_C,
    .groups = "drop"
  ) %>%
  mutate(
    uncert_rank = percent_rank(total_var)
  , mid_uncertain  = uncert_rank >= 0.60
  , most_uncertain = uncert_rank >= 0.80
  , lowish_uncertain = uncert_rank <= 0.40
  , least_uncertain = uncert_rank <= 0.20
  )

df <- for_ternary.b %>% 
  mutate(
    cdf_upper  = cdf_upper ^ (1)
  , cdf_lower  = cdf_lower ^ (1)
  , cdf_middle = cdf_middle ^ (1)
  ) %>%
  rename(A = cdf_lower, B = cdf_middle, C = cdf_upper) %>%
  mutate(colss = tern_lab_mix(df$B, df$A, df$C
                              , colA = "#46ef83"
                              , colB = "#c04dbd"
                              , colC = "#bf111c"
                              , soften = -1))

df$colss <- tern_lab_mix(df$B, df$A, df$C
                         , colA = "#46ef83"
                         , colB = "#c04dbd"
                         , colC = "#bf111c"
                         , soften = -1)

df2 <- df %>% filter(C > 0.40, A > 0.50)
df2 <- df %>% filter(B > 0.80)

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
    tern.plot.background = NULL,
    tern.panel.background = NULL,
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

predout %>% filter(bootid == 6) %>%
  dplyr::select(index, lon, lat) %>% 
  left_join(., df %>% 
              filter(bootid == 6) %>%
              dplyr::select(bootid, index, colss)) %>% { 
    ggplot(., ggplot2::aes(lon, lat)) + 
    geom_tile(ggplot2::aes(fill = colss)) + 
    scale_fill_identity()}

most_uncert  <- for_ternary.uncert %>% arrange(desc(uncert_rank)) %>% dplyr::slice(1:6) %>% pull(index)
least_uncert <- for_ternary.uncert %>% arrange(uncert_rank) %>% dplyr::slice(1:6) %>% pull(index)

{
  ggtern::ggtern(
    data = df %>% filter(index %in% most_uncert),
    mapping = ggtern::aes(x = A, y = B, z = C)  # IMPORTANT: ggtern::aes()
  ) +
    # Points colored by group (color scale is ggplot2)
    ggplot2::geom_point(
      #mapping = ggplot2::aes(color = group),  # standard aes() ok here
    #  ggplot2::aes(color = colss),
      size = 4,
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
      tern.plot.background = NULL,
      tern.panel.background = NULL,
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
    ) +
    facet_wrap(~index)
}

predout %>% 
  filter(bootid == 6) %>%
  dplyr::select(index, lon, lat) %>% 
  left_join(., df %>% 
              filter(bootid == 6) %>%
              dplyr::select(bootid, index, colss)) %>%
  left_join(for_ternary.uncert) %>%
  mutate(
    uncert = ifelse(uncert_rank >= 0.8, 5, 1)
  , uncert = ifelse(uncert_rank >= 0.6 & uncert_rank < 0.8, 4, uncert)
  , uncert = ifelse(uncert_rank >= 0.4 & uncert_rank < 0.6, 3, uncert)
  , uncert = ifelse(uncert_rank >= 0.2 & uncert_rank < 0.4, 2, uncert)
  , uncert = ifelse(uncert_rank <= 0.2, 1, uncert)
  ) %>% { 
    ggplot(., ggplot2::aes(lon, lat)) + 
      geom_tile(aes(fill = as.factor(uncert))) + 
      scale_fill_viridis_d(
        breaks = c(1, 2, 3, 4, 5)
      , labels = c("<20%", "20-40", "40-60", "60-80", ">80%")
      , name   = "Uncertainty Band")
    }


indexid <- predout %>% 
  filter(
    lon > 20.5 & lon < 21.0
  , lat < -31.2 & lat > -31.8) %>% 
  dplyr::slice(1) %>% 
  pull(index)

{
  ggtern::ggtern(
    data = df %>% filter(index == indexid),
    mapping = ggtern::aes(x = A, y = B, z = C)  # IMPORTANT: ggtern::aes()
  ) +
    # Points colored by group (color scale is ggplot2)
    ggplot2::geom_point(
      #mapping = ggplot2::aes(color = group),  # standard aes() ok here
      ggplot2::aes(color = colss),
      size = 5,
      alpha = 0,
      shape = 17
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
   #   tern.plot.background = "white",
      tern.panel.background = "white",
      col.T = "#46ef83",
      col.L = "#c04dbd",
      col.R = "#bf111c",
      col.grid.minor = "white",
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

# --- Beautified ternary plot: filled density + colored points ---
p <- ggtern::ggtern(
  data = df,
  mapping = ggtern::aes(x = A, y = B, z = C)  # IMPORTANT: ggtern::aes()
) +
  # color field background
  ggplot2::geom_point(
    data = bg,
    mapping = ggtern::aes(A, B, C),
    color = bg$col,
    size = 0.6,
    alpha = 0.3,
    inherit.aes = FALSE
  ) +
  # Points colored by group (color scale is ggplot2)
  ggplot2::geom_point(
    size = 1.8,
    alpha = 0.75,
    color = col
  ) +
  # Ternary axis labels
  ggplot2::labs(
    T = "A",
    L = "B",
    R = "C"
  ) +
  # Clean look (ggtern theme)
  ggtern::theme_rgbw() +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
    plot.subtitle = ggplot2::element_text(hjust = 0.5),
    panel.grid.major = ggplot2::element_line(color = "grey85"),
    panel.grid.minor = ggplot2::element_blank(),
    legend.box = "vertical"
  )

p
