#' Put together a report composed of all of the model evaluation figures 
#'
#'
#' @title build_report

#' @param distsummary distributional_summaries_test
#' @param viacross variable_importance_among
#' @param corrplot plotted_cor
#' @param aoamap AOA_map
#' @param mapplot plotted_map
#' @param outpath path to where to save output
#' @param overwrite Boolean to recalculate and save over a previously saved file or not
#' @return list of figures for saving as a report
#' @author Morgan Kain
#' @export

build_report <- function(distsummary, viacross, corrplot, aoamap, mapplot, outpath, overwrite) {
  
  if (file.exists(outpath) & !overwrite) {
    message("Report already saved")
    return(outpath)
  }
  
  set_of_figs <- list(
      distsummary$cluster_plot[[1]]
    , distsummary$cluster_plot[[2]]
    , distsummary$confusion_plot[[1]]
    , distsummary$confusion_plot[[1]]
    , viacross$vi_gg[[1]]
    , viacross$pdp_rf_gg[[1]]
    , viacross$pdp_gbm_gg[[1]]
    , corrplot$corrplot[[1]]
    , aoamap$aoa_plot[[1]]
    , mapplot$predmap[[1]]
    )
  
  out_file <- outpath
  dir.create(dirname(out_file), showWarnings = FALSE)
  
  pdf(out_file, width = 7, height = 5)
  for (p in seq_along(set_of_figs)) {
    if (length(class(set_of_figs[[p]])) > 2) {
      grid::grid.newpage()
      grid::grid.draw(set_of_figs[[p]])
    } else {
      print(set_of_figs[[p]])
    }
  }
  
  dev.off()
  
  return(outpath)
  
}
