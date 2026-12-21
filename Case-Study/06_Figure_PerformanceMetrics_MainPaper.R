################################################################################
## Figure: performance of each method, apparent vs external validation
## (C-statistic, calibration intercept, calibration slope and Brier score,
## with 95% CIs)
##
## Output: PeformanceMetricsComparison_Portrait.pdf/.svg
##         PeformanceMetricsComparison_Landscape.pdf/.svg
##
## Reads the performance CSVs written by the method scripts to `tables_dir`
## and saves to `figures_dir`. 
################################################################################

library(dplyr)
library(ggplot2)
library(patchwork)

## ---------------------------------------------------------------------------
## Settings
## ---------------------------------------------------------------------------

## One row per method x stage: which CSV in tables_dir holds its performance.
## Where a file has several rows, `model` keeps the row whose Model column has
## that value, or `row` keeps that row number.
performance_sources <- tibble::tribble(
  ~Model,                  ~Stage,                ~file,                                  ~model,                        ~row,
  "Reference values",      "Apparent",            "ReferenceRanges_ApparentPerformance.csv",  NA,                        NA,
  "Reference values",      "External Validation", "ReferenceRanges_ExternalValidation.csv",   NA,                        NA,
  "Regression imputation", "Apparent",            "RI_ApparentPerformance.csv",               NA,                        NA,
  "Regression imputation", "External Validation", "RI_ExternalValidation.csv",                NA,                        NA,
  "Pattern submodel",      "Apparent",            "PSM_ApparentPerformance.csv",              NA,                        6,
  "Pattern submodel",      "External Validation", "PSM_ExternalValidation.csv",               "Pattern Sub Model(Overall)", NA,
  "XGBoost",               "Apparent",            "XGB_ApparentPerformance.csv",              NA,                        NA,
  "XGBoost",               "External Validation", "XGB_ExternalValidation.csv",               NA,                        NA
)

method_order <- c("Reference values", "Regression imputation",
                  "Pattern submodel", "XGBoost")
stage_colours <- c("Apparent" = "#4B9500", "External Validation" = "#6a3d9a")

## Measures to plot, in panel order. `column` is the column name in the results
## tables. CIs come from <column>_lower/<column>_upper if the table has them,
## otherwise from <column>_var (Wald); with neither, the point is plotted alone.
## `ref` draws a dashed reference line (NA for none).
perf_measures <- tibble::tribble(
  ~column,     ~label,                                ~ref,
  "AUC",       "Discrimination (C-statistic) (95% CI)", NA,
  "Cal_Int",   "Calibration intercept (95% CI)",        0,
  "Cal_Slope", "Calibration slope (95% CI)",            1,
  "Brier",     "Brier score (95% CI)",                  NA
)

## ---------------------------------------------------------------------------
## Functions
## ---------------------------------------------------------------------------

## Read one method x stage and return the estimates (and CIs/variances) as one row.
read_performance <- function(tables_dir, file, model, row, Model, Stage) {
  path <- file.path(tables_dir, file)
  if (!file.exists(path)) stop("File not found: ", path, call. = FALSE)
  d <- read.csv(path, check.names = FALSE)
  what <- paste0(Model, " / ", Stage, " (", file, ")")
  
  if (!is.na(model)) {
    if (!"Model" %in% names(d)) stop(what, ": no Model column.", call. = FALSE)
    d <- d[d$Model == model, , drop = FALSE]
  }
  if (!is.na(row)) d <- d[row, , drop = FALSE]
  if (nrow(d) != 1) {
    stop(what, ": ", nrow(d), " rows; set `model` or `row` in ",
         "performance_sources to pick one.", call. = FALSE)
  }
  
  missing <- setdiff(perf_measures$column, names(d))
  if (length(missing)) {
    stop(what, ": no column(s) ",
         paste(missing, collapse = ", "), ". Columns found: ",
         paste(names(d), collapse = ", "), call. = FALSE)
  }
  
  ## Estimates, plus whichever CI/variance columns this table has
  ci_cols <- as.vector(outer(perf_measures$column,
                             c("_var", "_lower", "_upper"), paste0))
  out <- d |>
    select(all_of(perf_measures$column), any_of(ci_cols)) |>
    mutate(across(everything(), as.numeric))
  if (anyNA(out[perf_measures$column])) {
    stop(what, ": missing or non-numeric estimate in ",
         paste(perf_measures$column[colSums(is.na(out[perf_measures$column])) > 0],
               collapse = ", "), call. = FALSE)
  }
  mutate(out, Model = Model, Stage = Stage, .before = 1)
}

## Combine all methods and add 95% CIs: taken from <m>_lower/<m>_upper where
## the table gives them, otherwise estimate +/- 1.96 * sqrt(<m>_var).
build_performance_data <- function(tables_dir, sources = performance_sources) {
  d <- bind_rows(Map(read_performance,
                     file = sources$file, model = sources$model,
                     row = sources$row, Model = sources$Model,
                     Stage = sources$Stage,
                     MoreArgs = list(tables_dir = tables_dir)))
  z <- qnorm(0.975)
  for (m in perf_measures$column) {
    col <- function(suffix) {
      x <- d[[paste0(m, suffix)]]
      if (is.null(x)) rep(NA_real_, nrow(d)) else x
    }
    se    <- sqrt(col("_var"))
    lower <- coalesce(col("_lower"), d[[m]] - z * se)
    upper <- coalesce(col("_upper"), d[[m]] + z * se)
    no_ci <- is.na(lower) | is.na(upper)
    if (any(no_ci)) {
      message("No CI for ", m, " (no _lower/_upper or _var column): ",
              paste(d$Model[no_ci], d$Stage[no_ci], sep = " / ", collapse = "; "))
    }
    d[[paste0(m, "_lower")]] <- lower
    d[[paste0(m, "_upper")]] <- upper
  }
  d |>
    mutate(Model = factor(Model, levels = method_order),
           Stage = factor(Stage, levels = names(stage_colours)))
}

## One forest-plot panel; `ref` draws a dashed reference line (e.g. 0 or 1).
performance_panel <- function(d, measure, xlab, ref = NULL) {
  dodge <- position_dodge(width = 0.5)
  p <- ggplot(d, aes(x = .data[[measure]], y = Model, colour = Stage))
  if (!is.null(ref) && !is.na(ref)) {
    p <- p + geom_vline(xintercept = ref, linetype = "dashed", colour = "gray50")
  }
  p +
    geom_errorbar(aes(xmin = .data[[paste0(measure, "_lower")]],
                      xmax = .data[[paste0(measure, "_upper")]]),
                  width = 0.2, orientation = "y", position = dodge,
                  na.rm = TRUE) +
    geom_point(size = 3, position = dodge) +
    scale_colour_manual(values = stage_colours) +
    labs(x = xlab, y = NULL, colour = NULL) +
    theme_bw() +
    theme(axis.text.y = element_text(face = "bold"))
}

plot_performance_comparison <- function(d) {
  panels <- Map(performance_panel, measure = perf_measures$column,
                xlab = perf_measures$label, ref = perf_measures$ref,
                MoreArgs = list(d = d))
  wrap_plots(panels, ncol = 1) +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom")
}

## Save as PDF and SVG, portrait and landscape.
save_performance_figure <- function(p, figures_dir,
                                    name = "PeformanceMetricsComparison") {
  dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
  sizes <- list(Portrait = c(8.5, 11), Landscape = c(11, 8.5))
  for (o in names(sizes)) for (ext in c("pdf", "svg")) {
    ## cairo_pdf keeps hyphens as hyphens (pdf() prints "C-statistic" with a
    ## minus sign) and embeds fonts
    ggsave(file.path(figures_dir, paste0(name, "_", o, ".", ext)), plot = p,
           width = sizes[[o]][1], height = sizes[[o]][2], units = "in",
           device = if (ext == "pdf") cairo_pdf else "svg")
  }
  invisible(p)
}

## ---------------------------------------------------------------------------
## Run
## ---------------------------------------------------------------------------

performance_data <- build_performance_data(tables_dir)
performance_plot <- plot_performance_comparison(performance_data)
save_performance_figure(performance_plot, figures_dir)
