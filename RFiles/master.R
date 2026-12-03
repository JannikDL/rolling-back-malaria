# This code runs all the R codes for the empirical part

rm(list = ls())
Sys.unsetenv("WINDOW_VARIANT")

folder <- "/Users/janniklink/Downloads/Bachelor_Thesis/Repository/RFiles"
raw <- folder

source(file.path(folder, "00_setup.R"))

source(file.path(folder, "01_build_dhs.R"))

source(file.path(folder, "02_build_tfr.R"))

source(file.path(folder, "03_validate_tfr.R"))

source(file.path(folder, "04_build_pfpr.R"))

source(file.path(folder, "05_build_panel.R"))

Sys.setenv(WINDOW_VARIANT = "woman")
source(file.path(folder, "02_build_tfr.R"))
source(file.path(folder, "05_build_panel.R"))
Sys.unsetenv("WINDOW_VARIANT")

source(file.path(folder, "06_analysis.R"))

source(file.path(folder, "06c_eventstudy_figure.R"))

source(file.path(folder, "08_build_pedp.R"))

source(file.path(folder, "07_robustness.R"))

source(file.path(folder, "09_older_women.R"))

source(file.path(folder, "10_facts_figures.R"))

source(file.path(folder, "11_age_groups.R"))

source(file.path(folder, "11c_eventstudy_agegroups_figure.R"))

source(file.path(folder, "12_pfpr_popweighted.R"))
