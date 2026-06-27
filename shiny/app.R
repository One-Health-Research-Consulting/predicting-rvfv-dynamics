#####################################################################################
## R shiny app for exploring different cutoffs for transmission regime assignments ##
#####################################################################################

#### Packages and setup ------------------------------------------------------------
library(shiny)
library(arrow)
library(dplyr)
library(ggplot2)
library(purrr)
library(readr)
library(tidyr)

cutoff_grid   <- read_csv("cutoff_grid.csv", show_col_types = FALSE)
num_per_param <- max(cutoff_grid$param_index[cutoff_grid$param_name != "reference"])

param_lower <- c(
  lwr.u  = 0.01, mid.l  = 0.08, mid.u  = 0.25, upr.l  = 0.40
, lwr_dl = 0.35, lwr_dh = 0.20, mid_d  = 0.20, upr_d  = 0.02
)

param_upper <- c(
  lwr.u  = 0.10, mid.l  = 0.20, mid.u  = 0.52, upr.l  = 0.70
, lwr_dl = 0.65, lwr_dh = 0.425, mid_d  = 0.425, upr_d  = 0.10
)

param_ref <- c(
  lwr.u  = 0.05, mid.l  = 0.15, mid.u  = 0.35, upr.l  = 0.50
, lwr_dl = 0.50, lwr_dh = 0.30, mid_d  = 0.30, upr_d  = 0.05
)

## Inline HTML helpers: s() = seroprevalence term (red), r() = regime name (bold black)
## si() = seroprevalence term that inherits block text color (bold, for colored regime backgrounds)
s  <- function(x) paste0('<span style="color:#cc2200;">{', x, '}</span>')
si <- function(x) paste0('<span style="color:inherit;font-weight:bold;">{', x, '}</span>')
r  <- function(x) paste0('<b>', x, '</b>')

param_labels <- c(
  lwr_dl = paste0(r("LOW"), " sero percent ", s("low"), " -- seroprevalence density threshold for low seroprevalence for Epi LOW")
, lwr.u  = paste0(s("low"), " sero max", " -- upper seroprevalence bound for what defines low seroprevalence")
, lwr_dh = paste0(r("HIGH"), " sero percent ", s("low"), " -- seroprevalence density threshold for low seroprevalence for Epi HIGH")
, upr_d  = paste0(r("LOW"), "/", r("HIGH"), " sero percent ", s("high"), " -- seroprevalence density threshold for high seroprevalence")
, upr.l  = paste0(s("high"), " sero min", " -- lower seroprevalence bound for what defines high seroprevalence")
, mid_d  = paste0(r("LOW"), "/", r("HIGH"), " sero percent ", s("mid"), " -- seroprevalence density threshold for mid seroprevalence")
, mid.l  = paste0(s("mid"), " sero percent min", " -- lower seroprevalence bound for what defines mid seroprevalence")
, mid.u  = paste0(s("mid"), " sero percent max", " -- upper seroprevalence bound for what defines mid seroprevalence"))

param_labels_for_banner <- c(
    lwr_dl = paste0(r("LOW"), " sero percent ", si("low"))
  , lwr.u  = paste0(si("low"), " sero max")
  , lwr_dh = paste0(r("HIGH"), " sero percent ", si("low"))
  , upr_d  = paste0(r("LOW"), "/", r("HIGH"), " sero percent ", si("high"))
  , upr.l  = paste0(si("high"), " sero min")
  , mid_d  = paste0(r("LOW"), "/", r("HIGH"))
  , mid.l  = paste0(si("mid"), " sero percent min")
  , mid.u  = paste0(si("mid"), " sero percent max"))

regime_colors <- c(
  "Epidemic-Low"  = "#A82E2E"
, "Epidemic-High" = "#C77979"
, "Endemic-Low"   = "#85C1D8"
, "Endemic-High"  = "#2266A0"
, "Intermediate"  = "#DCDCDC")

## Average PDFs per regime group for the dynamic guide plot
example_pdfs <- read_csv("example_pdfs.csv", show_col_types = FALSE) |>
  mutate(grouping = ifelse(grouping == "Uncertain", "Intermediate", grouping)) |>
  group_by(grouping, bin) |>
  summarize(val = mean(val), .groups = "drop") |>
  mutate(grouping = factor(grouping, levels = names(regime_colors))) |>
  filter(!is.na(grouping))

parquet_cache <- new.env(hash = TRUE, parent = emptyenv())


#### Helper Functions --------------------------------------------------------------

## Map a continuous slider value to a 1-indexed position in the precomputed sweep
val_to_index <- function(p, val) {
  idx <- round((val - param_lower[p]) / (param_upper[p] - param_lower[p]) * (num_per_param - 1L)) + 1L
  max(1L, min(num_per_param, as.integer(idx)))
}

## Recover the stored parameter value for a given sweep index
index_to_val <- function(p, idx) {
  param_lower[p] + (idx - 1L) / (num_per_param - 1L) * (param_upper[p] - param_lower[p])
}

## TRUE when a slider value is at (or within floating-point rounding of) the reference
at_reference <- function(p, val) {
  is.null(val) || abs(val - param_ref[p]) < 1e-9
}

## Load and cache a sweep parquet file; p = "reference" and idx = 0 for the baseline
load_sweep_data <- function(p, idx) {
  key <- paste0("sweep_", p, "_", sprintf("%03d", idx), ".parquet")
  if (!exists(key, envir = parquet_cache)) {
    dat <- read_parquet(key) |>
      mutate(grouping = factor(grouping,
        levels = c("Epidemic-Low", "Epidemic-High", "Endemic-Low", "Endemic-High", "Intermediate")))
    assign(key, dat, envir = parquet_cache)
  }
  get(key, envir = parquet_cache)
}


#### User Interface ----------------------------------------------------------------

ui <- fluidPage(
  tags$head(tags$style(HTML("
    .banner {
      background: #1e3a5f; color: #ffffff;
      border-radius: 6px; padding: 12px 18px; margin-bottom: 12px;
      font-family: monospace; font-size: 13px; line-height: 2.0;
    }
    .banner .set-label {
      font-size: 16px; font-weight: bold; letter-spacing: 0.4px;
      margin-bottom: 2px;
    }
    .banner .ref-label {
      font-size: 16px; font-weight: bold; color: #9ecff5;
      margin-bottom: 2px;
    }
    .banner .param-row { color: #c8ddf5; }
    .banner .active-param { color: #ffffff; font-weight: bold; }
    h4 { margin-top: 14px; margin-bottom: 6px; font-size: 14px; color: #333; }
    .well { padding: 12px; }
    .help-box {
      background: #f7f7f7; border-left: 3px solid #1e3a5f;
      border-radius: 0 4px 4px 0; padding: 9px 11px; margin-top: 14px;
      font-size: 11px; line-height: 1.75; color: #333;
    }
    .help-box b { color: #111; }
    .help-banner {
      background: #162d4a; border-radius: 6px; padding: 10px 18px;
      margin-bottom: 12px; font-size: 11px; line-height: 1.75; color: #c8ddf5;
    }
    .help-banner b { color: #ffffff; }
  ")))

, titlePanel("RVF Transmission Regime Explorer")

, fluidRow(column(12, uiOutput("banner")))

, fluidRow(column(12,
    div(class = "help-banner",
      HTML(paste0(
        '<div style="display:flex; gap:20px; align-items:flex-start;">'

        , '<div style="flex:0 0 150px; border-right:1px solid rgba(255,255,255,0.15); padding-right:16px;">'
        , '<b>Nomenclature:</b><br>'
        , '&#8212; ', r("CAPS"), ' = regime<br>'
        , '&#8212; ', "Curly brackets ", s("red"), " or ", si("white"), ' = seroprevalence'
        , '</div>'

        , '<div style="display:flex; gap:8px; flex:1;">'

        , '<div style="flex:1; background:#C77979; border-radius:4px; padding:8px 10px; color:#fff;">'
        , '<span style="color:#fff;font-weight:bold;">Epidemic-High</span><br>'
        , "At least '", param_labels_for_banner["lwr_dh"]
        , "' of the distribution is below '", param_labels_for_banner["lwr.u"]
        , "' and <em>greater than</em> '", param_labels_for_banner["upr_d"]
        , "' is above '", param_labels_for_banner["upr.l"], "'"
        , '</div>'

        , '<div style="flex:1; background:#A82E2E; border-radius:4px; padding:8px 10px; color:#fff;">'
        , '<span style="color:#fff;font-weight:bold;">Epidemic-Low</span><br>'
        , "At least '", param_labels_for_banner["lwr_dl"]
        , "' of the distribution is below '", param_labels_for_banner["lwr.u"]
        , "' and <em>less than</em> '", param_labels_for_banner["upr_d"]
        , "' is above '", param_labels_for_banner["upr.l"], "'"
        , '</div>'

        , '<div style="flex:1; background:#DCDCDC; border-radius:4px; padding:8px 10px; color:#333;">'
        , '<span style="color:#333;font-weight:bold;">Intermediate</span><br>'
        , 'Areas that do not satisfy any of the above criteria'
        , '</div>'

        , '<div style="flex:1; background:#85C1D8; border-radius:4px; padding:8px 10px; color:#1a3a4a;">'
        , '<span style="color:#1a3a4a;font-weight:bold;">Endemic-Low</span><br>'
        , "At least '", param_labels_for_banner["mid_d"]
        , "' of the distribution is between '", param_labels_for_banner["mid.l"]
        , "' and '", param_labels_for_banner["mid.u"]
        , "', and the distribution has a mode at 0"
        , '</div>'

        , '<div style="flex:1; background:#2266A0; border-radius:4px; padding:8px 10px; color:#fff;">'
        , '<span style="color:#fff;font-weight:bold;">Endemic-High</span><br>'
        , "At least '", param_labels_for_banner["mid_d"]
        , "' of the distribution is between '", param_labels_for_banner["mid.l"]
        , "' and '", param_labels_for_banner["mid.u"]
        , "', and the distribution has a mode above 0"
        , '</div>'

        , '</div>'
        , '</div>'
      ))
    )
  ))

, sidebarLayout(
    sidebarPanel(
      width = 3
    , h4("Parameter to explore")
    , radioButtons(
        "param_choice"
      , label       = NULL
      , choiceNames  = unname(lapply(param_labels, HTML))
      , choiceValues = names(param_labels)
      , selected     = "mid_d"
      )
    , h4("Parameter value")
    , uiOutput("single_slider")
    )

  , mainPanel(
      width = 9
    , plotOutput("pdf_guide",  height = "280px")
    , plotOutput("regime_map", height = "420px")
    )
  )
)


#### Server ------------------------------------------------------------------------

server <- function(input, output, session) {

  ## Rebuild slider whenever the selected parameter changes; value resets to reference
  output$single_slider <- renderUI({
    p <- req(input$param_choice)
    sliderInput(
      "param_val"
    , label = NULL
    , min   = param_lower[p]
    , max   = param_upper[p]
    , value = param_ref[p]
    , step  = NULL
    , width = "100%"
    )
  })

  slider_val <- debounce(reactive(input$param_val), 350)

  param_index <- reactive({
    p   <- req(input$param_choice)
    val <- req(slider_val())
    val_to_index(p, val)
  })

  ## Core display state: "reference" or "{param}_{index}"
  display_key <- reactive({
    p   <- req(input$param_choice)
    val <- slider_val()
    if (at_reference(p, val)) "reference" else paste0(p, "_", param_index())
  })

  map_data <- reactive({
    p <- req(input$param_choice)
    if (display_key() == "reference") {
      load_sweep_data("reference", 0L)
    } else {
      load_sweep_data(p, param_index())
    }
  })

  ## Notify when the displayed map changes (not on reset-to-reference)
  prev_key <- reactiveVal(NULL)

  observeEvent(display_key(), {
    new_key <- display_key()
    old_key <- prev_key()
    if (!is.null(old_key) && new_key != old_key && new_key != "reference") {
      p   <- input$param_choice
      idx <- param_index()
      showNotification(
        paste0("Map updated — ", p, " = ", round(index_to_val(p, idx), 4))
      , type     = "message"
      , duration = 2
      )
    }
    prev_key(new_key)
  }, ignoreNULL = TRUE)

  ## Banner
  output$banner <- renderUI({
    p   <- req(input$param_choice)
    val <- slider_val()

    if (at_reference(p, val)) {
      return(HTML(paste0(
        '<div class="banner">'
      , '<div class="ref-label">Displaying reference map (all parameters at reference values)</div>'
      , "</div>"
      )))
    }

    idx <- param_index()

    HTML(paste0(
      '<div class="banner">'
    , '<div class="set-label">Exploring: ', param_labels[p]
    , " &ensp;|&ensp; current value = ", round(index_to_val(p, idx), 4)
    , " (step ", idx, " of ", num_per_param, ")"
    , " &ensp;| reference = ", param_ref[p], "</div>"
    , "</div>"
    ))
  })

  ## Full parameter set reflecting the current slider state
  current_params <- reactive({
    p   <- req(input$param_choice)
    val <- slider_val()
    cp  <- param_ref
    if (!at_reference(p, val)) cp[p] <- val
    cp
  })

  ## Dynamic PDF guide showing the three seroprevalence regions on example distributions
  output$pdf_guide <- renderPlot({
    cp  <- current_params()
    bw  <- 0.025

    ## Proportion of distribution in each region, per group
    props <- example_pdfs |>
      group_by(grouping) |>
      summarize(
        prop_low  = sum(val[bin <= cp["lwr.u"]]) * bw
      , prop_mid  = sum(val[bin >= cp["mid.l"] & bin <= cp["mid.u"]]) * bw
      , prop_high = sum(val[bin >= cp["upr.l"]]) * bw
      , .groups   = "drop"
      )

    ## One row per (group × region) for text labels at the top of each rectangle
    region_defs <- tibble(
      region  = c("low",         "mid",                           "high")
    , xmin    = c(0,             cp["mid.l"],                     cp["upr.l"])
    , xmax    = c(cp["lwr.u"],   cp["mid.u"],                     1)
    , x_pos   = c(cp["lwr.u"]/2, (cp["mid.l"] + cp["mid.u"])/2,  (cp["upr.l"] + 1)/2)
    , bg      = c("#E0943A",     "#4e9e58",                       "#7b3fa0")
    )

    label_dat <- region_defs |>
      crossing(props) |>
      mutate(
        pct   = case_when(
          region == "low"  ~ prop_low
        , region == "mid"  ~ prop_mid
        , region == "high" ~ prop_high
        )
      , label = paste0(region, "\n", round(pct * 100, 1), "%")
      )

    ggplot(example_pdfs, aes(bin, val)) +
      annotate("rect", xmin = 0,           xmax = cp["lwr.u"], ymin = -Inf, ymax = Inf, fill = "#E0943A", alpha = 0.18) +
      annotate("rect", xmin = cp["mid.l"], xmax = cp["mid.u"], ymin = -Inf, ymax = Inf, fill = "#4e9e58", alpha = 0.18) +
      annotate("rect", xmin = cp["upr.l"], xmax = 1,           ymin = -Inf, ymax = Inf, fill = "#7b3fa0", alpha = 0.18) +
      geom_vline(xintercept = cp["lwr.u"],  linetype = "dashed", colour = "#E0943A", linewidth = 0.5) +
      geom_vline(xintercept = cp["mid.l"],  linetype = "dashed", colour = "#4e9e58", linewidth = 0.5) +
      geom_vline(xintercept = cp["mid.u"],  linetype = "dashed", colour = "#4e9e58", linewidth = 0.5) +
      geom_vline(xintercept = cp["upr.l"],  linetype = "dashed", colour = "#7b3fa0", linewidth = 0.5) +
      geom_area(aes(fill = grouping), alpha = 0.65) +
      scale_fill_manual(values = regime_colors, guide = "none") +
      geom_text(
        data         = label_dat
      , aes(x = x_pos, y = Inf, label = label)
      , vjust        = 1.15
      , size         = 2.8
      , fontface     = "bold"
      , inherit.aes  = FALSE
      ) +
      scale_x_continuous(limits = c(0, 1), expand = c(0, 0), name = "Seroprevalence") +
      scale_y_continuous(expand = expansion(mult = c(0, 0.25)), name = "Density") +
      coord_cartesian(clip = "off") +
      facet_wrap(~grouping, nrow = 1) +
      theme_minimal(base_size = 10) +
      theme(
        panel.grid.minor   = element_blank()
      , panel.grid.major.x = element_blank()
      , strip.text         = element_text(size = 9, face = "bold")
      , axis.text.x        = element_text(size = 7)
      , axis.text.y        = element_text(size = 7)
      )
  })

  ## Map
  output$regime_map <- renderPlot({
    ggplot(map_data(), aes(lon, lat, fill = grouping)) +
      geom_tile(colour = NA) +
      scale_fill_manual(
        values = regime_colors
      , name   = "Transmission Regime"
      , drop   = FALSE
      ) +
      coord_fixed(ratio = 1.1, xlim = c(-26, 58), ylim = c(-35, 38)) +
      labs(x = NULL, y = NULL) +
      theme_minimal(base_size = 13) +
      theme(
        legend.position = "right"
      , legend.key.size = unit(14, "pt")
      , panel.grid      = element_blank()
      , axis.text       = element_blank()
      , axis.ticks      = element_blank()
      )
  })
}

shinyApp(ui, server)
