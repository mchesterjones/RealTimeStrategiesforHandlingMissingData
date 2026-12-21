################################################################################
### 04 Baseline table
################################################################################
## Baseline characteristics and vital signs in the development and validation
## cohorts. Writes output/tables/Descriptive_BaselineTable.csv, which the
## Quarto document formats. Run via run_all.R.
##
## Needs (from local_settings.R):
##   Development/Validation dataset : sampled observation sets
##   baseline_table      : one row per woman, with hospital_site
##   n_obs_development, n_obs_validation (optional): total observations
##     before sampling. If not given, the number of sampled observation sets
##     is used.


if (!exists("n_obs_development")) n_obs_development <- nrow(development_dataset)
if (!exists("n_obs_validation")) n_obs_validation <- nrow(validation_dataset)


################################################################################
## Create one row per person
################################################################################

## One row per woman, from the sampled observation sets
baseline_vars <- c("maternalage", "Gravidity_total", "Previous_Preg_SMM", "previous_cs",
                   "Smoker", "previous_earlypregnancyloss", "imd_quintile", "broad_ethnicity")

dev_baseline <- development_dataset %>%
  select(EntityID, all_of(baseline_vars), starts_with("history_")) %>%
  distinct()
val_baseline <- validation_dataset %>%
  select(EntityID, all_of(baseline_vars), starts_with("history_")) %>%
  distinct()

################################################################################
## Formatting helpers
################################################################################
## Mean (SD); median [min–max], with decimal places for each part
cont_summary <- function(x, d_mean = 1, d_sd = 1, d_med = 0) {
  x <- x[!is.na(x)]
  paste0(formatC(mean(x), format = "f", digits = d_mean), " (",
         formatC(sd(x), format = "f", digits = d_sd), "); ",
         formatC(median(x), format = "f", digits = d_med), " [",
         formatC(min(x), format = "f", digits = d_med), "–",
         formatC(max(x), format = "f", digits = d_med), "]")
}

## N (%) for a yes/no variable coded 1/0, TRUE/FALSE or "Yes"/"No"
is_yes <- function(x) as.character(x) %in% c("1", "TRUE", "Yes", "yes", "Y")
n_pct <- function(n, total) {
  paste0(formatC(n, format = "d", big.mark = ","), " (",
         formatC(100 * n / total, format = "f", digits = 1), "%)")
}
binary_summary <- function(x) n_pct(sum(is_yes(x)), length(x))

## N (%) for each level of a categorical variable (NA shown as "Missing")
categorical_rows <- function(x_dev, x_val, levels, labels = levels) {
  x_dev <- ifelse(is.na(x_dev), "Missing", as.character(x_dev))
  x_val <- ifelse(is.na(x_val), "Missing", as.character(x_val))
  data.frame(
    row_type = "indent",
    label = labels,
    development = sapply(levels, function(l) n_pct(sum(x_dev == l), length(x_dev))),
    validation = sapply(levels, function(l) n_pct(sum(x_val == l), length(x_val)))
  )
}

row <- function(label, development, validation, row_type = "bold") {
  data.frame(row_type = row_type, label = label, development = development, validation = validation)
}

################################################################################
## Header and outcome
################################################################################
header_rows <- rbind(
  row("", paste0("(N=", formatC(nrow(dev_baseline), format = "d", big.mark = ","), ")"),
      paste0("(N=", formatC(nrow(val_baseline), format = "d", big.mark = ","), ")"), "header"),
  row("", paste0("(N=", formatC(n_obs_development, format = "d", big.mark = ","), " obs)"),
      paste0("(N=", formatC(n_obs_validation, format = "d", big.mark = ","), " obs)"), "header")
)

outcome_row <- row("Severe maternal morbidities within 48 hours of observation",
                   paste0("N=", n_pct(sum(development_dataset$n_within_48h == 1), nrow(development_dataset))),
                   paste0("N=", n_pct(sum(validation_dataset$n_within_48h == 1), nrow(validation_dataset))))

################################################################################
## Continuous characteristics
################################################################################
continuous_rows <- rbind(
  row("Age*, years",
      cont_summary(development_dataset$maternalage, 1, 1, 0),
      cont_summary(validation_dataset$maternalage, 1, 1, 0)),
  row("Gravidity*",
      cont_summary(development_dataset$Gravidity_total, 2, 1, 0),
      cont_summary(validation_dataset$Gravidity_total, 2, 1, 0)),
  row("Gestational age*, days¹",
      cont_summary(development_dataset$ga, 0, 1, 0),
      cont_summary(validation_dataset$ga, 0, 1, 0)),
  row("Body Mass Index*²",
      cont_summary(development_dataset$BMI, 1, 1, 1),
      cont_summary(validation_dataset$BMI, 1, 1, 1))
)

################################################################################
## Vital signs (sampled observation sets)
################################################################################
vital_rows <- rbind(
  row("Vital Signs*", "", "", "section"),
  row("Pulse (beats per minute)",
      cont_summary(development_dataset$Pulse, 1, 1, 0),
      cont_summary(validation_dataset$Pulse, 1, 1, 0), "indent"),
  row("Systolic blood pressure (mmHg)",
      cont_summary(development_dataset$SystolicBP, 1, 1, 0),
      cont_summary(validation_dataset$SystolicBP, 1, 1, 0), "indent"),
  row("Diastolic blood pressure (mmHg)",
      cont_summary(development_dataset$DiastolicBP, 1, 1, 0),
      cont_summary(validation_dataset$DiastolicBP, 1, 1, 0), "indent"),
  row("Temperature (°C)",
      cont_summary(development_dataset$Temp, 1, 1, 1),
      cont_summary(validation_dataset$Temp, 1, 1, 1), "indent"),
  row("Oxygen saturation (%)",
      cont_summary(development_dataset$O2Saturations, 1, 1, 0),
      cont_summary(validation_dataset$O2Saturations, 1, 1, 0), "indent"),
  row("Respiratory rate (breaths per minute)",
      cont_summary(development_dataset$Resps, 1, 1, 0),
      cont_summary(validation_dataset$Resps, 1, 1, 0), "indent")
)

################################################################################
## Binary characteristics
################################################################################
binary_rows <- rbind(
  row("Previous severe maternal morbidity*",
      binary_summary(dev_baseline$Previous_Preg_SMM), binary_summary(val_baseline$Previous_Preg_SMM)),
  row("Previous caesarean section*",
      binary_summary(dev_baseline$previous_cs), binary_summary(val_baseline$previous_cs)),
  row("Smoked during pregnancy*",
      binary_summary(dev_baseline$Smoker), binary_summary(val_baseline$Smoker)),
  row("Previous early pregnancy loss*",
      binary_summary(dev_baseline$previous_earlypregnancyloss), binary_summary(val_baseline$previous_earlypregnancyloss))
)

################################################################################
## Index of Multiple Deprivation fifth (1 = most deprived)
################################################################################
imd_rows <- rbind(
  row("Index of Multiple Deprivation* Fifth", "", "", "section"),
  categorical_rows(dev_baseline$imd_quintile, val_baseline$imd_quintile,
                   levels = c("1", "2", "3", "4", "5"),
                   labels = c("20% Most Deprived", "20-40% Most Deprived", "Middle 20%",
                              "20-40% Least Deprived", "20% Least Deprived"))
)

################################################################################
## Ethnicity
################################################################################
## Group the detailed categories in the data into the table's rows
ethnicity_group <- function(x) {
  case_when(
    x %in% c("White", "British", "Irish", "White-Other") ~ "White",
    x == "Bangladeshi" ~ "Asian - Bangladeshi",
    x == "Pakistani" ~ "Asian - Pakistani",
    x %in% c("Indian", "Chinese", "Asian-Other") ~ "Asian - Other",
    x == "Black African" ~ "Black - African",
    x == "Black Caribbean" ~ "Black - Caribbean",
    x == "Black-Other" ~ "Black - Other Black",
    x %in% c("White and Asian", "White and Black Caribbean",
             "White and Black African", "Mixed-Other") ~ "Mixed",
    x == "Any Other ethnic group" ~ "Other",
    is.na(x) ~ "Missing",
    TRUE ~ x
  )
}
dev_baseline$ethnicity_group <- ethnicity_group(dev_baseline$broad_ethnicity)
val_baseline$ethnicity_group <- ethnicity_group(val_baseline$broad_ethnicity)

ethnicity_levels <- c("White", "Asian - Bangladeshi", "Asian - Pakistani", "Asian - Other",
                      "Black - African", "Black - Caribbean", "Black - Other Black", "Mixed",
                      "Other", "Missing")
ethnicity_labels <- c("White", "Asian - Bangladeshi", "Asian - Pakistani", "Asian - Other\u00B3",
                      "Black - African", "Black - Caribbean", "Black - Other Black", "Mixed",
                      "Other", "Missing")

## Check: every woman is in exactly one ethnicity row (stops with an error if not)
stopifnot(all(dev_baseline$ethnicity_group %in% ethnicity_levels),
          all(val_baseline$ethnicity_group %in% ethnicity_levels))

ethnicity_rows <- rbind(
  row("Ethnicity", "", "", "section"),
  categorical_rows(dev_baseline$ethnicity_group, val_baseline$ethnicity_group,
                   levels = ethnicity_levels, labels = ethnicity_labels)
)

table(dev_baseline$broad_ethnicity, dev_baseline$ethnicity_group, useNA = "ifany")

################################################################################
## Combine and save
################################################################################
baseline_summary <- rbind(header_rows, outcome_row, continuous_rows, vital_rows,
                          binary_rows, imd_rows, ethnicity_rows)
rownames(baseline_summary) <- NULL

readr::write_excel_csv(baseline_summary, file.path(tables_dir, "Descriptive_BaselineTable.csv"))