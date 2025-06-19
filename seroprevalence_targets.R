################################################################################
### Project build script                                                     ###
################################################################################

# Load packages (in packages.R) and load project-specific functions in R folder
suppressPackageStartupMessages(source("packages.R"))
for (f in list.files(here::here("R"), full.names = TRUE)) source (f)

# Setup  -----------------------------------------------------------------------


# Groups of targets ------------------------------------------------------------

## Data input
data_input_targets <- tar_plan(
  tar_target(imported_data, import_data(c(
    "africa_country_codes"
  , "correcting_ADM1_names_sero"
  , "correcting_ADM1_names_cases"
  , "Africa_administrative_boundaries_wa"
  , "Africa_country_boundaries_wa"
  , "sero_data_bron"
  , "sero_data_clark"
  , "clark_sources_needed"
  , "bron_sources"
  , "case_data_bron"
  , "rvf_outbreaks_wahis"
  ))
 )
)

## Data processing
data_processing_targets <- tar_plan(
  tar_target(cleaned_data        , clean_data(imported_data))
, tar_target(data_need_priorities, determine_data_needs(cleaned_data))
)

## Analysis
# analysis_targets <- tar_plan()

## Summarize Analysis
# cleanup_targets <- tar_plan()

## Plot Output
plotting_targets <- tar_plan(
  tar_target(plotted_data, plot_data(cleaned_data))
)

## Save Outputs
write_targets <- tar_plan(
  tar_target(write_data_need_priorities, write.csv(
    data_need_priorities
  , "outputs/data_need_priorities.csv"
  ))
, tar_target(write_plotted_data, {
    ggsave(
      filename = "outputs/data_plots.pdf" 
    , plot     = marrangeGrob(plotted_data$plot, nrow = 1, ncol = 1) 
    , width    = 15
    , height   = 9
    )
  })
)

## Report
#report_targets <- tar_plan()

# List targets -----------------------------------------------------------------

list(
  data_input_targets
, data_processing_targets
#, analysis_targets
#, cleanup_targets
, plotting_targets
#, report_targets
, write_targets
)
