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

reference_vals <- cutoff_grid |>
  filter(param_name == "reference") |>
  dplyr::select(lwr.l, upr.u, lwr.u, mid.l, mid.u, upr.l, lwr_dl, lwr_dh, mid_d, upr_d) |>
  c() |>
  unlist()

param_lower <- c(
  lwr.u  = 0.01, mid.l  = 0.08, mid.u  = 0.25, upr.l  = 0.40
, lwr_dl = 0.35, lwr_dh = 0.20, mid_d  = 0.20, upr_d  = 0.02)

param_upper <- c(
  lwr.u  = 0.10, mid.l  = 0.20, mid.u  = 0.52, upr.l  = 0.70
, lwr_dl = 0.65, lwr_dh = 0.425, mid_d  = 0.425, upr_d  = 0.10)

param_ref <- c(
  lwr.u  = 0.05, mid.l  = 0.15, mid.u  = 0.35, upr.l  = 0.50
, lwr_dl = 0.50, lwr_dh = 0.30, mid_d  = 0.30, upr_d  = 0.05)

## Inline HTML helpers: s() = seroprevalence term (red), r() = regime name (bold black)
## si() = seroprevalence term that inherits block text color (bold, for colored regime backgrounds)
s  <- function(x) paste0('<span style="color:#cc2200;">{', x, '}</span>')
si <- function(x) paste0('<span style="color:inherit;font-weight:bold;">{', x, '}</span>')
r  <- function(x) paste0('<b>', x, '</b>')

param_labels <- c(
  lwr.u  = paste0("[A] -- Upper bound for what defines low seroprevalence (see pale orange in example distributions)"
                , "; Reference = ", reference_vals["lwr.u"])
, lwr_dl = paste0("[a.1] -- Minimum % of the seroprevalence distribution that must be below [A] for an 'Epi Low' classification"
                  , "; Reference = ", reference_vals["lwr_dl"])
, lwr_dh = paste0("[a.2] -- Minimum % of the seroprevalence distribution that must be below [A] for an 'Epi High' classification"
                  , "; Reference = ", reference_vals["lwr_dh"])
, upr.l  = paste0("[B] -- Lower bound for what defines high seroprevalence (see pale purple in example distributions)"
                  , "; Reference = ", reference_vals["upr.l"])
, upr_d  = paste0("[b1] -- Minimum % of the seroprevalence distribution that must be above [B] for an 'Epi High' classification"
                  , "; Reference = ", reference_vals["upr_d"])
, mid.l  = paste0("[C.1] -- Lower bound for what defines mid seroprevalence (see pale green in example distributions)"
                  , "; Reference = ", reference_vals["mid.l"])
, mid.u  = paste0("[C.2] -- Upper bound for what defines mid seroprevalence (see pale green in example distributions)"
                  , "; Reference = ", reference_vals["mid.u"])
, mid_d  = paste0("[c] -- Minimum % of the seroprevalence distribution that must be between [C.1] and [C.2] for an 'Endemic' classification"
                  , "; Reference = ", reference_vals["mid_d"]))

regime_colors <- c(
  "Epidemic-Low"  = "#A82E2E"
, "Epidemic-High" = "#C77979"
, "Endemic-Low"   = "#85C1D8"
, "Endemic-High"  = "#2266A0"
, "Intermediate"  = "#DCDCDC")

## Average PDFs per regime group for the dynamic guide plot
example_pdfs <- read_csv("example_pdfs.csv", show_col_types = FALSE) |>
  mutate(grouping = ifelse(grouping == "Uncertain", "Intermediate", grouping)) |>
  group_by(grouping, bin, index) |>
  summarize(val = mean(val), .groups = "drop") |>
  mutate(grouping = factor(grouping, levels = names(regime_colors))) |>
  filter(!is.na(grouping))

example_sym_chars <- c(
  "Epidemic-Low"  = "▲"
, "Epidemic-High" = "●"
, "Endemic-Low"   = "■"
, "Endemic-High"  = "◆")

example_sym_pch <- c(
  "Epidemic-Low"  = 17
, "Epidemic-High" = 19
, "Endemic-Low"   = 15
, "Endemic-High"  = 18)

example_pdf_locs <- {
  ex_idx <- example_pdfs |>
    distinct(grouping, index) |>
    mutate(grouping = as.character(grouping))
  read_parquet("sweep_reference_000.parquet") |>
    filter(index %in% ex_idx$index) |>
    select(index, lon, lat) |>
    inner_join(ex_idx, by = "index") |>
    mutate(grouping = factor(grouping, levels = names(regime_colors)))
}

example_sym_dat <- data.frame(
  grouping = factor(names(example_sym_chars), levels = names(regime_colors))
, sym      = unname(example_sym_chars)
, stringsAsFactors = FALSE)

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

, fluidRow(column(12, uiOutput("help_banner")))

, sidebarLayout(
    sidebarPanel(
      width = 3
    , h4("Parameter")
    , radioButtons(
        "param_choice"
      , label        = NULL
      , choiceNames  = unname(lapply(param_labels, HTML))
      , choiceValues = names(param_labels)
      , selected     = "lwr.u")
    , h4("Parameter value")
    , uiOutput("single_slider"))

  , mainPanel(
      width = 9
    , uiOutput("threshold_banner")
    , plotOutput("pdf_guide",  height = "280px")
    , plotOutput("regime_map", height = "720px"))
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
    , width = "100%")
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
      , duration = 2)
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
      , "</div>")))
    }

    idx <- param_index()

    HTML(paste0(
      '<div class="banner">'
    , '<div class="set-label">Exploring: ', param_labels[p]
    , " &ensp;|&ensp; current value = ", round(index_to_val(p, idx), 4)
    , " (step ", idx, " of ", num_per_param, ")"
    , " &ensp;| reference = ", param_ref[p], "</div>"
    , "</div>"))
  })

  ## Full parameter set reflecting the current slider state
  current_params <- reactive({
    p   <- req(input$param_choice)
    val <- slider_val()
    cp  <- param_ref
    if (!at_reference(p, val)) cp[p] <- val
    cp
  })

  ## Proportions in each seroprevalence region per example grouping, plus per-criterion fail flags
  example_props <- reactive({
    cp <- current_params()
    example_pdfs |>
      group_by(grouping) |>
      summarize(
        prop_low  = sum(val[bin <= cp["lwr.u"]]) / sum(val)
      , prop_mid  = sum(val[bin >= cp["mid.l"] & bin <= cp["mid.u"]]) / sum(val)
      , prop_high = sum(val[bin >= cp["upr.l"]]) / sum(val)
      , .groups   = "drop") |>
      mutate(
        fail_low = case_when(
          as.character(grouping) == "Epidemic-Low"  ~ prop_low < cp["lwr_dl"]
        , as.character(grouping) == "Epidemic-High" ~ prop_low < cp["lwr_dh"]
        , TRUE ~ FALSE)
      , fail_mid = case_when(
          as.character(grouping) %in% c("Epidemic-Low", "Epidemic-High") ~ prop_mid > cp["mid_d"]
        , as.character(grouping) %in% c("Endemic-Low",  "Endemic-High")  ~ prop_mid < cp["mid_d"]
        , TRUE ~ FALSE)
      , fail_high = case_when(
          as.character(grouping) == "Epidemic-High" ~ prop_high < cp["upr_d"]
        , TRUE ~ FALSE)
      , any_fail = fail_low | fail_mid | fail_high)
  })

  ## Dynamic criteria banner showing live numeric values; highlights the active parameter
  output$help_banner <- renderUI({
    cp <- current_params()
    p  <- req(input$param_choice)

    fmt <- function(pname) {
      raw <- cp[pname]
      disp <- if (grepl("_", pname)) paste0(round(raw * 100), "%") else as.character(round(raw, 3))
      if (pname == p && !at_reference(p, slider_val())) {
        paste0('<span style="background:rgba(255,220,50,0.45);color:#000;border-radius:2px;',
               'padding:0 3px;font-weight:bold;">', disp, '</span>')
      } else {
        disp
      }
    }

    HTML(paste0(
      '<div class="help-banner">'
      , '<div style="display:flex; gap:8px;">'

      , '<div style="flex:1; background:#A82E2E; border-radius:4px; padding:8px 10px; color:#fff;">'
      , '<span style="font-weight:bold;">Epidemic-Low</span><br>'
      , "At least ", fmt("lwr_dl"), " of the seroprevalence distribution is below ", fmt("lwr.u")
      , " and <em>less than</em> ", fmt("upr_d"), " of the seroprevalence distribution is above ", fmt("upr.l")
      , '</div>'

      , '<div style="flex:1; background:#C77979; border-radius:4px; padding:8px 10px; color:#fff;">'
      , '<span style="font-weight:bold;">Epidemic-High</span><br>'
      , "At least ", fmt("lwr_dh"), " of the seroprevalence distribution is below ", fmt("lwr.u")
      , " seroprevalence and <em>greater than</em> ", fmt("upr_d"), " of the seroprevalence distribution is above "
      , fmt("upr.l")
      , '</div>'

      , '<div style="flex:1; background:#DCDCDC; border-radius:4px; padding:8px 10px; color:#333;">'
      , '<span style="font-weight:bold;">Intermediate</span><br>'
      , 'Areas that do not satisfy any of the above criteria'
      , '</div>'

      , '<div style="flex:1; background:#85C1D8; border-radius:4px; padding:8px 10px; color:#1a3a4a;">'
      , '<span style="font-weight:bold;">Endemic-Low</span><br>'
      , "At least ", fmt("mid_d"), " of the seroprevalence distribution is between ", fmt("mid.l")
      , " and ", fmt("mid.u"), ", and the seroprevalence distribution has a mode at 0"
      , '</div>'

      , '<div style="flex:1; background:#2266A0; border-radius:4px; padding:8px 10px; color:#fff;">'
      , '<span style="font-weight:bold;">Endemic-High</span><br>'
      , "At least ", fmt("mid_d"), " of the seroprevalence distribution is between ", fmt("mid.l")
      , " and ", fmt("mid.u"), ", and the seroprevalence distribution has a mode above 0"
      , '</div>'

      , '</div>'
      , '</div>'))
  })

  ## Banner showing True % vs Threshold % for each example distribution × seroprevalence region
  output$threshold_banner <- renderUI({
    cp <- current_params()
    ep <- example_props() |> filter(grouping != "Intermediate")

    grp_styles <- list(
      "Epidemic-Low"  = list(bg = "#A82E2E", col = "#fff")
    , "Epidemic-High" = list(bg = "#C77979", col = "#fff")
    , "Endemic-Low"   = list(bg = "#85C1D8", col = "#1a3a4a")
    , "Endemic-High"  = list(bg = "#2266A0", col = "#fff"))

    cmp <- function(a, b) if (a > b) " &gt; " else " &lt; "
    stk <- function(text, condition) if (isTRUE(condition)) paste0('<s>', text, '</s>') else text

    blocks <- purrr::map(names(grp_styles), function(grp) {
      bg  <- grp_styles[[grp]]$bg
      col <- grp_styles[[grp]]$col
      p   <- ep |> filter(as.character(grouping) == grp)
      thr_low  <- if (grp == "Epidemic-High") cp["lwr_dh"] else cp["lwr_dl"]
      thr_mid  <- cp["mid_d"]
      thr_high <- cp["upr_d"]
      low_str  <- paste0('True: <b>', round(p$prop_low  * 100, 1), '%</b>')
      mid_str  <- paste0('True: <b>', round(p$prop_mid  * 100, 1), '%</b>')
      high_str <- paste0('True: <b>', round(p$prop_high * 100, 1), '%</b>')
      paste0(
        '<div style="flex:1; background:', bg, '; border-radius:4px; padding:8px 10px;'
      , ' color:', col, '; font-size:11px; line-height:1.8;">'
      , '<b>', grp, '</b><br>'
      , '<span style="color:#E0943A;font-weight:bold;">&#9632;</span>'
      , ' low &nbsp;&nbsp; ', stk(low_str,  p$fail_low)
      , cmp(p$prop_low,  thr_low),  'Threshold: ', round(thr_low  * 100), '%<br>'
      , '<span style="color:#4e9e58;font-weight:bold;">&#9632;</span>'
      , ' mid &nbsp;&nbsp; ', stk(mid_str,  p$fail_mid)
      , cmp(p$prop_mid,  thr_mid),  'Threshold: ', round(thr_mid  * 100), '%<br>'
      , '<span style="color:#9b59b6;font-weight:bold;">&#9632;</span>'
      , ' high &nbsp; ', stk(high_str, p$fail_high)
      , cmp(p$prop_high, thr_high), 'Threshold: ', round(thr_high * 100), '%'
      , '</div>')
    }) |> paste(collapse = "")

    HTML(paste0(
      '<div class="help-banner">'
    , '<div style="display:flex; gap:8px;">'
    , blocks
    , '</div>'
    , '</div>'))
  })

  ## Dynamic PDF guide showing the three seroprevalence regions on example distributions
  output$pdf_guide <- renderPlot({
    cp  <- current_params()
    ep  <- example_props()
    dyn_colors <- regime_colors
    failed_grps <- as.character(ep$grouping[ep$any_fail])
    dyn_colors[failed_grps] <- "#aaaaaa"

    ggplot(example_pdfs, aes(bin, val)) +
      annotate("rect", xmin = 0,           xmax = cp["lwr.u"], ymin = -Inf, ymax = Inf, fill = "#E0943A", alpha = 0.18) +
      annotate("rect", xmin = cp["mid.l"], xmax = cp["mid.u"], ymin = -Inf, ymax = Inf, fill = "#4e9e58", alpha = 0.18) +
      annotate("rect", xmin = cp["upr.l"], xmax = 1,           ymin = -Inf, ymax = Inf, fill = "#7b3fa0", alpha = 0.18) +
      geom_vline(xintercept = cp["lwr.u"],  linetype = "dashed", colour = "#E0943A", linewidth = 0.5) +
      geom_vline(xintercept = cp["mid.l"],  linetype = "dashed", colour = "#4e9e58", linewidth = 0.5) +
      geom_vline(xintercept = cp["mid.u"],  linetype = "dashed", colour = "#4e9e58", linewidth = 0.5) +
      geom_vline(xintercept = cp["upr.l"],  linetype = "dashed", colour = "#7b3fa0", linewidth = 0.5) +
      geom_area(aes(fill = grouping), alpha = 0.65) +
      scale_fill_manual(values = dyn_colors, guide = "none") +
      geom_text(
        data        = example_sym_dat
      , aes(x = 0.97, y = Inf, label = sym)
      , vjust       = 1.4
      , hjust       = 1
      , size        = 7
      , colour      = "black"
      , inherit.aes = FALSE) +
      scale_x_continuous(limits = c(0, 1), expand = c(0, 0)
                         , breaks = c(0.1, 0.3, 0.5, 0.7, 0.9)
                         , name = "Seroprevalence") +
      scale_y_continuous(expand = expansion(mult = c(0, 0.15)), name = "Density") +
      coord_cartesian(clip = "off") +
      facet_wrap(~grouping, nrow = 1) +
      theme_minimal(base_size = 10) +
      theme(
        panel.grid.minor   = element_blank()
      , panel.grid.major.x = element_blank()
      , strip.text         = element_text(size = 9, face = "bold"))
  })

  ## Map
  output$regime_map <- renderPlot({
    ggplot(map_data(), aes(lon, lat, fill = grouping)) +
      geom_tile(colour = NA) +
      scale_fill_manual(
        values = regime_colors
      , name   = "Transmission Regime"
      , drop   = FALSE) +
      geom_point(
        data        = example_pdf_locs
      , aes(x = lon, y = lat, shape = grouping)
      , colour      = "black"
      , fill        = "black"
      , size        = 3.5
      , stroke      = 1.5
      , inherit.aes = FALSE) +
      scale_shape_manual(values = example_sym_pch, na.value = NA, guide = "none") +
      coord_fixed(ratio = 1.1, xlim = c(-26, 58), ylim = c(-35, 38)) +
      labs(x = NULL, y = NULL) +
      theme_minimal(base_size = 13) +
      theme(
        legend.position = "right"
      , legend.key.size = unit(14, "pt")
      , panel.grid      = element_blank()
      , axis.text       = element_blank()
      , axis.ticks      = element_blank())
  })
}

shinyApp(ui, server)
