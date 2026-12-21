################################################################################
### 05 Coefficient tables (supplement)
################################################################################
## Development coefficients of the reference ranges, regression imputation and
## pattern sub-models, with readable term labels. Writes to output/tables/:
##   Coefficients_ReferenceRanges_Table.csv
##   Coefficients_RegressionImputation_Table.csv
##   Coefficients_PatternSubModels_Table.csv
## which the Quarto document formats. Run via run_all.R, after the method
## scripts.
##
## Reads (from tables_dir, written by the method scripts):
##   ReferenceRanges_Coefficients.csv, RI_Coefficients.csv : term, dev_coefficient
##   PSM_Coefficients.csv : Model, term, dev_coefficient
##
## Output columns: row_type ("plain", or "indent" for spline non-linear
## terms), label, then one column of coefficients per model.

digits <- 3

################################################################################
## Term labels
################################################################################
## Label for each variable, as named in the model after removing the method
## suffix (e.g. "_ri"). Terms with no label here are shown under their raw
## name and listed in a message: add them below.
term_labels <- c(
  "Intercept"                   = "Intercept",
  "imd_score"                   = "Index of Multiple Deprivation score",
  "maternalage"                 = "Age, years",
  "BMI"                         = "Body Mass Index",
  "Gravidity_total"             = "Gravidity",
  "ga"                          = "Gestational age, days",
  "Pulse"                       = "Pulse (beats per minute)",
  "Temp"                        = "Temperature (°C)",
  "SystolicBP"                  = "Systolic blood pressure (mmHg)",
  "DiastolicBP"                 = "Diastolic blood pressure (mmHg)",
  "Resps"                       = "Respiratory rate (breaths per minute)",
  "O2Saturations"               = "Oxygen saturation (%)",
  "Previous_Preg_SMM"           = "Previous severe maternal morbidity",
  "previous_cs"                 = "Previous caesarean section",
  "previous_earlypregnancyloss" = "Previous early pregnancy loss",
  "Smoker"                      = "Smoked during pregnancy"
)
term_suffixes <- c("_ri", "_meanimp", "_mi", "_rr", "_CompletewithImputation")

## Label one variable, e.g. "SystolicBP_ri" -> "Systolic blood pressure (mmHg)",
## "Smoker=Yes" -> "Smoked during pregnancy", "Pulse_rr=High" -> "Pulse (...): High".
## Returns the raw name (and records it) if there is no label.
unlabelled <- character(0)
label_var <- function(v) {
  level <- if (grepl("=", v)) sub("^.*=", "", v) else NA
  v <- sub("=.*$", "", v)
  v <- sub("^\\(Intercept\\)$", "Intercept", v)
  for (s in term_suffixes) v <- sub(paste0(s, "$"), "", v)
  if (v %in% names(term_labels)) {
    lab <- unname(term_labels[v])
  } else {
    unlabelled <<- c(unlabelled, v)
    lab <- v
  }
  if (!is.na(level) && tolower(level) != "yes") lab <- paste0(lab, ": ", level)
  lab
}

## Label each model term:
##   "SystolicBP_ri'" -> "Non-linear term" (indented under its variable)
##   "ga * Pulse"     -> "Gestational age, days \u00D7 Pulse (beats per minute)"
label_terms <- function(term) {
  unlabelled <<- character(0)
  term    <- trimws(term)
  base    <- sub("'+$", "", term)
  n_prime <- nchar(term) - nchar(base)   # trailing ' marks only
  multi   <- unique(base[n_prime > 1])   # splines with >1 non-linear term
  
  label <- vapply(seq_along(term), function(i) {
    if (n_prime[i] > 0) {
      return(if (base[i] %in% multi) paste0("Non-linear term ", n_prime[i])
             else "Non-linear term")
    }
    parts <- trimws(strsplit(base[i], "*", fixed = TRUE)[[1]])
    ## a ' inside an interaction part marks that part's non-linear term
    labs <- vapply(parts, function(p) {
      if (grepl("'", p)) paste0(label_var(sub("'+$", "", p)), " (non-linear term)")
      else label_var(p)
    }, character(1))
    paste(labs, collapse = " \u00D7 ")
  }, character(1))
  
  if (length(unlabelled)) {
    message("No label for: ", paste(unique(unlabelled), collapse = ", "),
            " (add to term_labels in 05_coefficient_tables.R)")
  }
  data.frame(row_type = ifelse(n_prime == 0, "plain", "indent"), label = label)
}

fmt_coef <- function(x) {
  out <- formatC(x, format = "f", digits = digits)
  out[is.na(x)] <- "–"            # en dash: term not in that model
  out
}

read_coefficients <- function(file, needed) {
  d <- read.csv(file.path(tables_dir, file), check.names = FALSE)
  missing <- setdiff(needed, names(d))
  if (length(missing)) {
    stop(file, ": no column(s) ", paste(missing, collapse = ", "),
         ". Columns found: ", paste(names(d), collapse = ", "), call. = FALSE)
  }
  d
}

################################################################################
## Reference ranges and regression imputation: one coefficient column
################################################################################
single_model_table <- function(file) {
  d <- read_coefficients(file, c("term", "dev_coefficient"))
  cbind(label_terms(d$term), coefficient = fmt_coef(d$dev_coefficient))
}

rr_table <- single_model_table("ReferenceRanges_Coefficients.csv")
ri_table <- single_model_table("RI_Coefficients.csv")

################################################################################
## Pattern sub-models: one column per pattern
################################################################################
psm <- read_coefficients("PSM_Coefficients.csv", c("Model", "term", "dev_coefficient"))
patterns  <- unique(psm$Model)
all_terms <- unique(psm$term)          # order of first appearance

psm_table <- label_terms(all_terms)
for (p in patterns) {
  coefs <- psm$dev_coefficient[psm$Model == p]
  names(coefs) <- psm$term[psm$Model == p]
  psm_table[[p]] <- fmt_coef(unname(coefs[all_terms]))
}

################################################################################
## Save
################################################################################
readr::write_excel_csv(rr_table,  file.path(tables_dir, "Coefficients_ReferenceRanges_Table.csv"))
readr::write_excel_csv(ri_table,  file.path(tables_dir, "Coefficients_RegressionImputation_Table.csv"))
readr::write_excel_csv(psm_table, file.path(tables_dir, "Coefficients_PatternSubModels_Table.csv"))


################################################################################
### 06 Reference values table (supplement)
################################################################################
## Reference values imputed for each vital sign, by stage of pregnancy and
## maternal age group. Writes to output/tables/:
##   ReferenceValues_Development_Table.csv
##   ReferenceValues_Validation_Table.csv
## which the Quarto document formats. Run via run_all.R, after
## 01_reference_ranges.R.
##
## Reads (from tables_dir): ReferenceRanges_Development_ReferenceValues.csv and
## ReferenceRanges_Validation_ReferenceValues.csv, with columns ga_group,
## ma_group and <vital>_groupmean / <vital>_groupmedian.

statistic <- "groupmean"   # the value imputed: "groupmean" or "groupmedian"
digits    <- 1

## Stage labels in the data (any case) -> label in the table, in table order
stage_labels <- c(
  "antenatal"   = "Antepartum",
  "antepartum"  = "Antepartum",
  "intrapartum" = "Intrapartum",
  "postnatal"   = "Postpartum",
  "postpartum"  = "Postpartum"
)
stage_order <- c("Antepartum", "Intrapartum", "Postpartum")

## Vital sign columns, in table order, with their column headings
## ("\n" splits a heading over two lines so the table fits a portrait page)
vitals <- c(
  "Pulse"         = "HR\n(beats/min)",
  "SystolicBP"    = "SBP\n(mmHg)",
  "DiastolicBP"   = "DBP\n(mmHg)",
  "Resps"         = "RR\n(breaths/min)",
  "Temp"          = "Temp.\n(\u00B0C)",
  "O2Saturations" = "SpO\u2082\n(%)"
)

reference_values_table <- function(file) {
  rv <- read.csv(file.path(tables_dir, file), check.names = FALSE)
  
  value_cols <- paste0(names(vitals), "_", statistic)
  missing <- setdiff(c("ga_group", "ma_group", value_cols), names(rv))
  if (length(missing)) {
    stop(file, ": no column(s) ", paste(missing, collapse = ", "), call. = FALSE)
  }
  stage <- stage_labels[tolower(trimws(rv$ga_group))]
  rv$ga_group <- ifelse(is.na(stage), rv$ga_group, stage)
  other_stages <- setdiff(unique(rv$ga_group), stage_order)
  if (length(other_stages)) {
    message(file, ": stage(s) not in stage_labels, put last: ",
            paste(other_stages, collapse = ", "))
  }
  
  ## Order by stage, then by the first number of the age group (16-19, 20-24, ...)
  age_start <- suppressWarnings(as.numeric(sub("^\\D*(\\d+).*$", "\\1", rv$ma_group)))
  rv <- rv[order(match(rv$ga_group, c(stage_order, other_stages)), age_start), ]
  
  out <- data.frame(
    stage = ifelse(duplicated(rv$ga_group), "", rv$ga_group),  # stage on first row only
    age   = gsub("-", "\u2013", rv$ma_group),                  # "16-19" -> en dash
    check.names = FALSE
  )
  for (v in names(vitals)) {
    out[[vitals[[v]]]] <- formatC(rv[[paste0(v, "_", statistic)]],
                                  format = "f", digits = digits)
  }
  names(out)[1:2] <- c("Stage of\npregnancy", "Maternal\nage (years)")
  out
}

readr::write_excel_csv(reference_values_table("ReferenceRanges_Development_ReferenceValues.csv"),
                       file.path(tables_dir, "ReferenceValues_Development_Table.csv"))
readr::write_excel_csv(reference_values_table("ReferenceRanges_Validation_ReferenceValues.csv"),
                       file.path(tables_dir, "ReferenceValues_Validation_Table.csv"))
################################################################################
### 07 Missingness patterns table (supplement)
################################################################################
## The four most common missingness patterns of the vital signs, plus all
## other patterns pooled, in the development and validation datasets: number
## of observation sets, events (SMM within 48 hours) and gestational age.
## Writes output/tables/PSM_PatternSummary_Table.csv, which the Quarto
## document formats. Run via run_all.R, after 03_pattern_submodels.R.
##
## Reads (from tables_dir), for _Development and _Validation:
##   PSM_PatternSummary_<dataset>.csv  : pattern_id, n_obs, events_48h, patternrank
##   PSM_GAandNumberofWomen_<dataset>.csv : pattern, ga_med, ga_min, ga_max
##
## pattern_id is TRUE/FALSE (observed or not) for each variable, joined by "_".
## The first six are the vital signs, in the order given in pattern_vars.

n_top <- 4   # patterns with their own sub-model; the rest are pooled as "Other"

## The variable at each position of pattern_id (only the vital signs are
## needed; positions after these are always observed). CHECK this matches the
## order of the variables in the code that builds pattern_id.
pattern_vars <- c("Temp", "Pulse", "SystolicBP", "DiastolicBP",
                  "O2Saturations", "Resps")
vital_names  <- c(Temp = "Temperature", Pulse = "Pulse",
                  SystolicBP = "BP", DiastolicBP = "BP",   # SBP and DBP shown as "BP"
                  O2Saturations = "Oxygen saturation", Resps = "Respiratory rate")

## "TRUE_TRUE_FALSE_..." -> "Pulse and BP" etc.
describe_pattern <- function(pattern_id) {
  vapply(strsplit(as.character(pattern_id), "_"), function(x) {
    observed <- as.logical(x[seq_along(pattern_vars)])
    if (all(observed)) return("All")
    if (!any(observed)) return("None")
    v <- unique(vital_names[pattern_vars[observed]])
    if (length(v) == 1) paste(v, "only")
    else paste(paste(v[-length(v)], collapse = ", "), "and", v[length(v)])
  }, character(1))
}

fmt_n <- function(x) formatC(x, format = "d", big.mark = ",")
pattern_rows <- function(dataset) {
  ps <- read.csv(file.path(tables_dir, paste0("PSM_PatternSummary_", dataset, ".csv")))
  ga <- read.csv(file.path(tables_dir, paste0("PSM_GAandNumberofWomen_", dataset, ".csv")))
  
  ## Top patterns by rank, then all others pooled
  ps$m <- pmin(ps$patternrank, n_top + 1)
  pooled <- aggregate(cbind(n_obs, events_48h) ~ m, data = ps, FUN = sum)
  
  ## Gestational age and labels: match on the pattern number in ga$pattern
  ga$m <- suppressWarnings(as.integer(sub("^\\D*(\\d+).*$", "\\1", ga$pattern)))
  if (anyNA(ga$m)) {
    stop("PSM_GAandNumberofWomen_", dataset, ".csv: can't find a pattern number in: ",
         paste(ga$pattern[is.na(ga$m)], collapse = ", "), call. = FALSE)
  }
  ga$label <- trimws(sub("^[^:]*:", "", ga$pattern))
  ga$label[ga$m > n_top] <- "Other\u00B2"
  pooled <- merge(pooled, ga[, c("m", "label", "ga_med", "ga_min", "ga_max")],
                  by = "m", all.x = TRUE, sort = TRUE)
  
  total <- sum(pooled$n_obs)
  rbind(
    data.frame(row_type = "section", Pattern = paste0(dataset, " dataset (N=", fmt_n(total), ")"),
               observed = "", obs = "", ga = ""),
    data.frame(
      row_type = "plain",
      Pattern  = paste0("m = ", pooled$m),
      observed = pooled$label,
      obs      = paste0(fmt_n(pooled$n_obs), " (", fmt_n(pooled$events_48h), ", ",
                        formatC(100 * pooled$events_48h / pooled$n_obs, format = "f", digits = 2),
                        "%)"),
      ga       = paste0(round(pooled$ga_med), " [", round(pooled$ga_min), ", ",
                        round(pooled$ga_max), "]")
    )
  )
}

pattern_table <- rbind(pattern_rows("Development"), pattern_rows("Validation"))
names(pattern_table) <- c("row_type", "Pattern", "Vital signs observed",
                          "Observation sets\n(events, %)",
                          "Gestational age\u00B9\nmedian [min, max]")

readr::write_excel_csv(pattern_table, file.path(tables_dir, "PSM_PatternSummary_Table.csv"))
################################################################################
### 08 XGBoost feature importance table (supplement)
################################################################################
## Importance of each predictor in the final XGBoost model, from
## xgb.importance(). Writes output/tables/XGB_FeatureImportance_Table.csv,
## which the Quarto document formats. Run via run_all.R, after the XGBoost
## script.
##
## Reads (from tables_dir): XGB_FeatureImportance.csv, with columns Feature,
## Gain, Cover, Frequency (each a proportion summing to 1 across features).
## Output: one row per feature, ordered by gain, each measure as a percentage.

digits <- 1

## Readable label for each feature (as named in the XGBoost training matrix).
## Features with no label here are shown under their raw name and listed in a
## message: add them below.
feature_labels <- c(
  "imd_score"                   = "Index of Multiple Deprivation score",
  "maternalage"                 = "Age, years",
  "BMI"                         = "Body Mass Index",
  "Gravidity_total"             = "Gravidity",
  "ga"                          = "Gestational age, days",
  "Pulse"                       = "Pulse (beats per minute)",
  "Temp"                        = "Temperature (°C)",
  "SystolicBP"                  = "Systolic blood pressure (mmHg)",
  "DiastolicBP"                 = "Diastolic blood pressure (mmHg)",
  "Resps"                       = "Respiratory rate (breaths per minute)",
  "O2Saturations"               = "Oxygen saturation (%)",
  "Previous_Preg_SMM"           = "Previous severe maternal morbidity",
  "previous_cs"                 = "Previous caesarean section",
  "previous_earlypregnancyloss" = "Previous early pregnancy loss",
  "Smoker"                      = "Smoked during pregnancy"
)

imp <- read.csv(file.path(tables_dir, "XGB_FeatureImportance.csv"))
missing <- setdiff(c("Feature", "Gain", "Cover", "Frequency"), names(imp))
if (length(missing)) {
  stop("XGB_FeatureImportance.csv: no column(s) ", paste(missing, collapse = ", "),
       ". Columns found: ", paste(names(imp), collapse = ", "), call. = FALSE)
}

unlabelled <- setdiff(imp$Feature, names(feature_labels))
if (length(unlabelled)) {
  message("No label for: ", paste(unlabelled, collapse = ", "),
          " (add to feature_labels in 08_xgb_importance_table.R)")
}

pct <- function(x) formatC(100 * x, format = "f", digits = digits)

imp <- imp[order(-imp$Gain), ]
importance_table <- data.frame(
  Rank            = seq_len(nrow(imp)),
  Predictor       = ifelse(imp$Feature %in% names(feature_labels),
                           feature_labels[imp$Feature], imp$Feature),
  "Gain (%)"      = pct(imp$Gain),
  "Cover (%)"     = pct(imp$Cover),
  "Frequency (%)" = pct(imp$Frequency),
  check.names = FALSE
)

readr::write_excel_csv(importance_table, file.path(tables_dir, "XGB_FeatureImportance_Table.csv"))
################################################################################
### 09 Performance tables (supplement)
################################################################################
## Apparent, internal validation (optimism and optimism-corrected) and external
## validation performance:
##   Performance_ByStrategy_Table.csv  : each missing data strategy
##   Performance_PSMPatterns_Table.csv : each pattern sub-model
## written to output/tables/ for the Quarto document. Run via run_all.R, after
## the method scripts.
##
## Reads (from tables_dir), for ReferenceRanges, RI, PSM and XGB:
##   *_ApparentPerformance.csv, *_ExternalValidation.csv : one row per model,
##     <metric> and <metric>_var (Wald CI) or <metric>_lower/_upper
##   *_InternalValidation.csv : bootstrap (metric, original, optimism,
##     corrected; PSM also Model) or, for XGB, cross-validation (Metric,
##     Apparent, Internal_CV, Optimism)
##
## Every number is taken from these files and only rounded. Nothing is
## recalculated: estimates, CIs (<metric>_CI, or <metric>_lower/_upper for R2),
## optimism and corrected values are all read as saved.

################################################################################
## Settings
################################################################################
## Metrics in table order. `iv` is the metric's name in the bootstrap internal
## validation files, `iv_xgb` in XGB_InternalValidation.csv (NA: not there).
metrics <- tibble::tribble(
  ~key,        ~label,                          ~iv,         ~iv_xgb,                 ~digits,
  "Cal_Int",   "Calibration intercept",         "Intercept", "Calibration Intercept", 3,
  "Cal_Slope", "Calibration slope",             "Slope",     "Calibration Slope",     2,
  "AUC",       "C-statistic",                   "AUC",       "AUC",                   2,
  "Brier",     "Brier score",                   "Brier",     "Brier Score",           3,
  "R2N",       "Nagelkerke R²",            "R2",        "R-Squared",             3,
  "R2CS",      "Cox–Snell R²",        NA,          "R2-CoxSnell",           3
)
optimism_digits <- 3
psm_overall     <- "Pattern Sub Model(Overall)"   # Model value of the combined PSM

## XGB_InternalValidation.csv has no corrected column. Name the column that
## holds the corrected values here; while NA, XGBoost corrected cells show "-".
xgb_corrected_column <- NA

################################################################################
## Helpers
################################################################################
read_tab <- function(file) read.csv(file.path(tables_dir, file), check.names = FALSE)

## Keep the one row where Model == model (if given)
pick_row <- function(d, model = NULL, file = "") {
  if (!is.null(model)) d <- d[d$Model == model, , drop = FALSE]
  if ("Recalibrated" %in% names(d)) d <- d[d$Recalibrated == "No", , drop = FALSE]
  if (nrow(d) != 1) stop(file, ": ", nrow(d), " rows for ", model, call. = FALSE)
  d
}

## Number with a proper minus sign
fmt <- function(x, digits) {
  x <- as.numeric(x)
  out <- formatC(x, format = "f", digits = digits)
  out <- sub("^-", "−", out)
  out[is.na(x)] <- "–"
  out
}

## "estimate (lower, upper)", taken from the file: the CI limits from
## <key>_lower/_upper if present, otherwise from the <key>_CI text, e.g.
## "0.725 (0.715, 0.736)". Only rounded, not recalculated.
est_ci <- function(d, key, digits) {
  est <- d[[key]]
  if (all(paste0(key, c("_lower", "_upper")) %in% names(d))) {
    lo <- d[[paste0(key, "_lower")]]; hi <- d[[paste0(key, "_upper")]]
  } else {
    ci <- d[[paste0(key, "_CI")]]
    if (is.null(ci)) stop("No ", key, "_CI or ", key, "_lower/_upper column", call. = FALSE)
    lims <- regmatches(ci, regexec("\\(\\s*([^,]+),\\s*([^)]+)\\)", ci))[[1]]
    lo <- as.numeric(lims[2]); hi <- as.numeric(lims[3])
  }
  paste0(fmt(est, digits), " (", fmt(lo, digits), ", ", fmt(hi, digits), ")")
}

## Bootstrap internal validation: optimism and corrected, as saved
internal_boot <- function(iv, m, what) {
  if (is.na(m$iv)) return(c(optimism = NA, corrected = NA))
  r <- iv[iv$metric == m$iv, , drop = FALSE]
  if (nrow(r) != 1) stop(what, ": no single '", m$iv, "' row in internal validation", call. = FALSE)
  c(optimism = r$optimism, corrected = r$corrected)
}

## Cross-validation (XGBoost): optimism as saved; corrected from
## xgb_corrected_column (blank until it is set)
internal_cv <- function(iv, m, what) {
  if (is.na(m$iv_xgb)) return(c(optimism = NA, corrected = NA))
  r <- iv[iv$Metric == m$iv_xgb, , drop = FALSE]
  if (nrow(r) != 1) stop(what, ": no single '", m$iv_xgb, "' row in internal validation", call. = FALSE)
  corrected <- if (is.na(xgb_corrected_column)) NA else r[[xgb_corrected_column]]
  c(optimism = r$Optimism, corrected = corrected)
}

## One table row per metric for one model
model_rows <- function(app, ext, iv, iv_type, what) {
  do.call(rbind, lapply(seq_len(nrow(metrics)), function(i) {
    m <- metrics[i, ]
    v <- switch(iv_type,
                boot = internal_boot(iv, m, what),
                cv   = internal_cv(iv, m, what),
                none = c(optimism = NA, corrected = NA))
    data.frame(row_type = "plain", label = m$label,
               apparent  = est_ci(app, m$key, m$digits),
               optimism  = fmt(v[["optimism"]], optimism_digits),
               corrected = fmt(v[["corrected"]], m$digits),
               external  = est_ci(ext, m$key, m$digits))
  }))
}

section <- function(title) {
  data.frame(row_type = "section", label = title, apparent = "", optimism = "",
             corrected = "", external = "")
}

table_names <- c("row_type", "label", "Apparent", "Optimism", "Corrected",
                 "External validation")

################################################################################
## Table 1: each missing data strategy
################################################################################
strategies <- list(
  list(title = "Reference values", prefix = "ReferenceRanges", iv = "boot", model = NULL),
  list(title = "Regression imputation", prefix = "RI", iv = "boot", model = NULL),
  list(title = "Pattern sub-models", prefix = "PSM", iv = "none", model = psm_overall),
  list(title = "XGBoost¹", prefix = "XGB", iv = "cv", model = NULL)
)

by_strategy <- do.call(rbind, lapply(strategies, function(s) {
  f <- function(stage) paste0(s$prefix, "_", stage, ".csv")
  app <- pick_row(read_tab(f("ApparentPerformance")), s$model, f("ApparentPerformance"))
  ext <- pick_row(read_tab(f("ExternalValidation")),  s$model, f("ExternalValidation"))
  iv  <- if (s$iv == "none") NULL else read_tab(f("InternalValidation"))
  rbind(section(s$title), model_rows(app, ext, iv, s$iv, s$title))
}))
names(by_strategy) <- table_names
names(by_strategy)[2] <- "Metric"

################################################################################
## Table 2: each pattern sub-model (sections by metric, rows by pattern)
################################################################################
psm_app <- read_tab("PSM_ApparentPerformance.csv")
psm_ext <- read_tab("PSM_ExternalValidation.csv")
psm_iv  <- read_tab("PSM_InternalValidation.csv")
patterns <- setdiff(unique(psm_app$Model), psm_overall)

psm_long <- do.call(rbind, lapply(patterns, function(p) {
  rows <- model_rows(pick_row(psm_app, p, "PSM_ApparentPerformance.csv"),
                     pick_row(psm_ext, p, "PSM_ExternalValidation.csv"),
                     psm_iv[psm_iv$Model == p, , drop = FALSE], "boot", p)
  rows$pattern <- sub("^\\D*", "", p)          # "Pattern 1" -> "1"
  rows
}))

psm_patterns <- do.call(rbind, lapply(metrics$label, function(lab) {
  r <- psm_long[psm_long$label == lab, ]
  r$label <- r$pattern
  rbind(section(lab), r[, names(section(""))])
}))
names(psm_patterns) <- table_names
names(psm_patterns)[2] <- "Pattern"

################################################################################
## Save
################################################################################
readr::write_excel_csv(by_strategy,  file.path(tables_dir, "Performance_ByStrategy_Table.csv"))
readr::write_excel_csv(psm_patterns, file.path(tables_dir, "Performance_PSMPatterns_Table.csv"))
