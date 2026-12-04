PROJECT_DIR <- dirname(normalizePath(sys.frame(1)$ofile, mustWork = TRUE))
CONFIG <- list(
  temperature_data = file.path(PROJECT_DIR, "data", "analysis_data_temperature_AMR.csv"),
  hydro_data_dir = file.path(PROJECT_DIR, "data", "hydro"),
  temperature_results_dir = file.path(PROJECT_DIR, "results", "temperature"),
  hydro_results_dir = file.path(PROJECT_DIR, "results", "hydro"),
  run_temperature_results = FALSE # validate the frozen selection table first
)
