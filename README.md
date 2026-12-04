# Climate and antimicrobial resistance: analysis code

R scripts for the temperature–clinical AMR meta-analysis and hydroclimatic synthesis.

The temperature meta-analysis uses `temperature_AMR_meta_analysis.R`. The hydroclimatic synthesis uses `hydro_AMR_meta_analysis.R` and `hydro_SWiM_analysis.R`.

Set input and output paths in `config.R`. For the temperature analysis, set `run_temperature_results = TRUE` after checking the selection table.

R packages: `metafor`, `dplyr`, `readr`, `openxlsx`, `clubSandwich`.
