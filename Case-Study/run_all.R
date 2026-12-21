################################################################################
### Run the full real-world analysis
################################################################################
## Open the project via real_world.Rproj (or set the working directory to
## this folder), create local_settings.R from local_settings_TEMPLATE.R,
## then run this file.

source("R/settings.R")
source("local_settings.R")

source("00_prepare_data.R")
source("01_reference_ranges.R")
source("02_regression_imputation.R")
source("03_pattern_submodels.R")
source("04_xgboost.R") ## Note: run xgboost_hyperparameters separately to identify best
source("05_baseline_table.R")

writeLines(capture.output(sessionInfo()), file.path(tables_dir, "sessionInfo.txt"))
