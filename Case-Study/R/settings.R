################################################################################
### Settings shared by all scripts
################################################################################
## Folder locations and data loading are in local_settings.R, which is not
## shared (see local_settings_TEMPLATE.R).

#compiler::enableJIT(0)
####################################################################
## Libraries
####################################################################
library(tidyverse)
library(rms)
library(pROC)
library(boot)
library(dcurves)
library(patchwork)
library(svglite)

####################################################################
## Output folders (relative to the project root)
####################################################################
tables_dir <- "output/tables"
#tables_dir <- "Case-Study/output/tables"

figures_dir <- "Case-Study/output/figures"
figures_descriptive_dir  <- "output/figures/descriptive"
figures_rr_dir           <- "output/figures/reference_ranges"
figures_ri_dir           <- "output/figures/regression_imputation"
figures_psm_dir          <- "output/figures/pattern_submodels"

dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figures_descriptive_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figures_rr_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figures_ri_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figures_psm_dir, recursive = TRUE, showWarnings = FALSE)

####################################################################
## Bootstrap settings
####################################################################
B_r2 <- 1000          # bootstrap samples for R2 confidence intervals

####################################################################
## Shared functions
####################################################################
source("R/functions.R")
