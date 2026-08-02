tar_config_set(reporter_make = "summary")

tar_option_set(
  # allow branches to error without stopping the pipeline
  error = Sys.getenv("TARGETS_ERROR", unset = "stop")
  # allows interactive session for failed branches
, workspace_on_error = TRUE
  # Use qs instead of rds for fast serialization
, format = "qs"
, resources = tar_resources(qs = tar_resources_qs(preset = "fast"))
  # Settings to limit memory usage,
  # See https://books.ropensci.org/targets/performance.html#memory
  # Discard targets after loading to clear memory
, memory = "transient"
  # Clean up memory before building next target
, garbage_collection = TRUE
, storage = "worker"
, retrieval = "worker"
)

# Set up a process controller if multiple cores are requested
if (Sys.getenv("NPROC", unset = "1") != "1") {
  tar_option_set(
    controller = crew::crew_controller_local(
      name = "local"
    , reset_globals = TRUE
    , workers = as.integer(Sys.getenv("NPROC", unset = "1"))
    , seconds_timeout  = 600
    , seconds_interval = 5
    , seconds_launch = 600
    , retry_tasks = TRUE
    , crashes_max = 30L
    , garbage_collection = TRUE
    , tasks_max = 50
    , local_log_directory = "logs/crew"
    , local_log_join = FALSE
    )
  )
}

## Special crew controller for targets that use more RAM
#controller_local <- crew_controller_local(
#  name         = "heavy_RAM_controller"
#, workers      = 3
#, seconds_idle = 10
#)
