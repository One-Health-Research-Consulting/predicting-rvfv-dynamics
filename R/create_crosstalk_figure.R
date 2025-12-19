#' Build html widget for data exploration using crosstalk
#'
#'
#' @title create_crosstalk_figure

#' @param prepped_preds summarized predictions with cases (see target prep_preds_for_validation)
#' @param axis_type whether to plot mean_var or PC1_PC2
#' @param case_type whether to plot human or animal cases on the map
#' @param outpath path for where to save the html widget
#' @return path to exported html widget
#' @author Morgan Kain
#' @export 

create_crosstalk_figure <- function(prepped_preds, axis_type, case_type, outpath) {
  
  df_hex <- prepped_preds$df_hex[[1]]
  
  ## Adjust names if plotting PC1 vs PC2
  if (axis_type == "PC1_PC2") {
    df_hex %<>% dplyr::select(-cdf_mean, -cdf_var, -var_mean_r) %>%
      rename(cdf_mean = PC1, cdf_var = PC2, var_mean_r = PC3)
  }
  
  ## Finding bins
  mean_breaks <- pretty(df_hex$cdf_mean, n = 20)
  var_breaks  <- pretty(df_hex$cdf_var,  n = 20)
  
  ## Adding bins for contours 
  df_hex %<>%
    mutate(
      mean_bin = cut(cdf_mean, breaks = mean_breaks, include.lowest = TRUE)
    , var_bin  = cut(cdf_var,  breaks = var_breaks,  include.lowest = TRUE)
    , bin_id   = paste0(mean_bin, " × ", var_bin)
    )
  
  ## True false for filtering for plotting
  if (case_type == "human") {
    df_hex %<>% mutate(had_case = ifelse(presence == 1, T, F))
  } else if (case_type == "animal") {
    df_hex %<>% mutate(had_case = ifelse(animal_presence == 1, T, F))
  } else {
    stop("Choose human or animal for case_type")
  }
    
  ## Setting up the linkage between the eventual figures
  sd_all   <- SharedData$new(df_hex,  key = ~shapeName, group = "rvf")
  sd_cases <- SharedData$new(df_hex %>% filter(had_case), key = ~shapeName, group = "rvf")
  
  ## First of the two plots. Contour plot with points on top
  p_contour <- plot_ly() %>%
    add_trace(
        data       = df_hex
      , x          = ~cdf_mean
      , y          = ~cdf_var
      , type       = "histogram2dcontour"
      , ncontours  = 15
      , contours   = list(coloring = "fill", showlines = TRUE)
      , line       = list(width = 1)
      , opacity    = 0.75
      , showscale  = FALSE
      , showlegend = FALSE
      , hoverinfo  = "skip"
      , name       = "Density"
    ) %>%
    ## All hexes
    add_markers(
        data       = sd_all
      , x          = ~cdf_mean
      , y          = ~cdf_var
      , marker     = list(size = 3, opacity = 0.1)
      , selected   = list(marker = list(opacity = 1))
      , unselected = list(marker = list(opacity = 0.10))
      , showlegend = FALSE
      , hoverinfo  = "skip"
    ) %>%
    ## Cases
    add_markers(
        data       = sd_cases
      , x          = ~cdf_mean
      , y          = ~cdf_var
      , marker     = list(size = 8, symbol = "circle-open")
      , selected   = list(marker = list(opacity = 1))
      , unselected = list(marker = list(opacity = 0.15))
      , hoverinfo  = "skip"
      , showlegend = FALSE
    ) %>%
    plotly::layout(
        xaxis      = list(title = "Axis One")
      , yaxis      = list(title = "Axis Two")
      , title      = list(title = axis_type)
      , height     = 650
      , hovermode  = FALSE              
      , dragmode   = "select"            
      , showlegend = FALSE
      , legend     = list(orientation = "h", x = 0, y = 1.02)
    ) %>%
    highlight(
        on         = "plotly_selected"
      , persistent = TRUE
      , dynamic    = TRUE
      , opacityDim = 0.10
    ) %>% 
    config(displayModeBar = FALSE)
  
  ## Building a custom legend because I cant get it to not keep re-duplicated 
   ## the legend every time I make a selection of data points
  legend_static <- div(
    style = "
    font-family: sans-serif;
    font-size: 13px;
    margin: 6px 0 8px 0;
    display: flex;
    gap: 18px;
    align-items: center;
  "
  , htmltools::span(style = "font-weight:600;", "Legend:")
  , htmltools::span(
      style = "display:inline-flex; align-items:center; gap:6px;"
    , htmltools::span(style = "width:10px; height:10px; border-radius:50%; background:#000; opacity:0.35; display:inline-block;")
    , "All cells"
    )
  , htmltools::span(
      style = "display:inline-flex; align-items:center; gap:6px;"
    , htmltools::span(style = "width:12px; height:12px; border-radius:50%; border:2px solid #000; background:transparent; display:inline-block;")
    , "Case cells"
    )
  )
  
  ## Update this plot
  p_contour_clean <- browsable(tagList(legend_static, p_contour))
  
  ## Some colors and a bounding box for the map
  pal  <- colorNumeric("viridis", domain = df_hex$var_mean_r, na.color = "#cccccc")
  bbox <- st_bbox(df_hex)
  
  ## The map
  m_map <- leaflet(
    sd_all
  , options = leafletOptions(preferCanvas = TRUE)
  , height  = "650px"
  , width   = "100%"
  ) %>%
    ## Simple back panel for a clean up
    addMapPane("bg", zIndex = 0) %>%
    addRectangles(
      lng1 = bbox[["xmin"]] - 10, lat1 = bbox[["ymin"]] - 10
    , lng2 = bbox[["xmax"]] + 10, lat2 = bbox[["ymax"]] + 10
    , fillColor = "white", fillOpacity = 1, stroke = FALSE
    , options = pathOptions(pane = "bg")
    ) %>%
    ## Main H3 hex layer
    addPolygons(
      layerId      = ~shapeName
      ## Doing my best to get the lines between the hexes to not show up ugly, 
       ## only partially working
    , stroke       = FALSE
    , weight       = 0
    , opacity      = 0
    , color        = NA
    , fillColor    = ~pal(var_mean_r)
    , fillOpacity  = 1
    , smoothFactor = 0
    , popup        = ~paste0(
        "<b>H3:</b> "      , shapeName            , "<br>"
      , "<b>mean:</b> "    , signif(cdf_mean, 4)  , "<br>"
      , "<b>var:</b> "     , signif(cdf_var, 4)   , "<br>"
      , "<b>var/mean:</b> ", signif(var_mean_r, 4), "<br>"
      , "<b>cases:</b> "   , cases
      )
    ) %>%
    ## Cases
    addCircleMarkers(
      data        = sd_cases
    , group       = "cases"
    , layerId     = ~shapeName
    , lng         = ~st_coordinates(st_centroid(geometry))[, 1]
    , lat         = ~st_coordinates(st_centroid(geometry))[, 2]
    , radius      = 3
    , stroke      = FALSE
    , fillOpacity = 1
    ) %>%
    fitBounds(bbox[["xmin"]], bbox[["ymin"]], bbox[["xmax"]], bbox[["ymax"]]) %>%
    leaflet::addLegend("bottomright", pal = pal, values = ~var_mean_r
                       , title = ifelse(axis_type == "PC1_PC2", "PC", "var / mean")
                       ) %>%
    ## Rather extensive setup to get the Crosstalk selection behavior to work how I want:
     ## selected fillOpacity = 1, non-selected = 0.2
    onRender("
    function(el, x) {
      var map = this;

      // Prefer the actual crosstalk group used by the widget; fall back to 'rvf'
      var grp = (x && x.crosstalk && x.crosstalk.group) ? x.crosstalk.group : 'rvf';

      // Collect keyed layers (polygons + circle markers) by their layerId (H3 key)
      function collectKeyedLayers() {
        var polys = [];
        var points = [];
        map.eachLayer(function(layer) {
          if (!layer || !layer.options) return;
          var key = layer.options.layerId;
          if (key === undefined || key === null) return;

          // Polygons have setStyle and a _path in SVG renderer, but also work in canvas
          // CircleMarkers have setStyle and usually a _radius
          if (layer.setStyle) {
            // Heuristic: CircleMarker typically has getLatLng; polygon typically has getBounds
            if (typeof layer.getLatLng === 'function' && typeof layer.getBounds !== 'function') {
              points.push(layer);
            } else {
              polys.push(layer);
            }
          }
        });
        return {polys: polys, points: points};
      }

      var layers = collectKeyedLayers();

      function applyOpacity(selectedKeys) {
        var hasSel = selectedKeys && selectedKeys.length > 0;
        var selSet = {};
        if (hasSel) selectedKeys.forEach(function(k){ selSet[k] = true; });

        layers.polys.forEach(function(layer) {
          var key = layer.options.layerId;
          var op  = (!hasSel || selSet[key]) ? 1.0 : 0.2;
          layer.setStyle({fillOpacity: op});
        });

        layers.points.forEach(function(layer) {
          var key = layer.options.layerId;
          var op  = (!hasSel || selSet[key]) ? 1.0 : 0.2;
          layer.setStyle({fillOpacity: op, opacity: op});
        });
      }

      // Listen to Crosstalk selections from plotly (same group)
      var sel = new crosstalk.SelectionHandle(grp);
      sel.on('change', function(e) { applyOpacity(e.value); });

      // Initial state (no selection)
      applyOpacity([]);
    }
  ")
  
  ## Build the ui (keeping it simple here)
  ui <- bscols(
    widths = c(6, 6)
  , div(p_contour_clean)
  , div(m_map)
  )
  
  save_html(browsable(ui), outpath)
  
  return()
  
}
