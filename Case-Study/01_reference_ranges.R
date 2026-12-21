################################################################################
### 01 Reference ranges (previously "mean imputation")
################################################################################
## Missing vital signs replaced by reference values (*_meanimp, created in
## data preparation). Development, internal validation, external validation
## and recalibration. Run via run_all.R (needs 00_prepare_data.R).

fig_dir <- figures_rr_dir

################################################################################
## Reference values (group means and medians)
################################################################################
reference_values <- development_dataset %>% group_by(ga_group, ma_group) %>%
  summarise(
    Temp_groupmean = mean(Temp, na.rm = TRUE),
    Temp_groupmedian = median(Temp, na.rm = TRUE),
    Pulse_groupmean = mean(Pulse, na.rm = TRUE),
    Pulse_groupmedian = median(Pulse, na.rm = TRUE),
    SystolicBP_groupmean = mean(SystolicBP, na.rm = TRUE),
    SystolicBP_groupmedian = median(SystolicBP, na.rm = TRUE),
    DiastolicBP_groupmean = mean(DiastolicBP, na.rm = TRUE),
    DiastolicBP_groupmedian = median(DiastolicBP, na.rm = TRUE),
    O2Saturations_groupmean = mean(O2Saturations, na.rm = TRUE),
    O2Saturations_groupmedian = median(O2Saturations, na.rm = TRUE),
    Resps_groupmean = mean(Resps, na.rm = TRUE),
    Resps_groupmedian = median(Resps, na.rm = TRUE),
    .groups = "drop"
  )

print(reference_values)


################################################################################
### 1.0 Reference ranges model
################################################################################
# create the distribution object
dd <- datadist(development_dataset)
options(datadist = 'dd')
# NOTE: non-linearity explored in earlier versions
# NOTE: Final model developed in earlier versions 
referenceranges_model <- lrm(Outcome ~
                               rcs(imd_score, 3) +
                               rcs(ga, 3) +
                               maternalage +
                               BMI +
                               rcs(Pulse_meanimp, 3) +
                               rcs(Temp_meanimp, 3) +
                               rcs(DiastolicBP_meanimp, 3) +
                               rcs(SystolicBP_meanimp, 3) +
                               rcs(O2Saturations_meanimp, 3) +
                               rcs(Resps_meanimp, 3) +
                               rcs(Gravidity_total, 3) +
                               Smoker +
                               previous_cs +
                               previous_earlypregnancyloss,
                             data = development_dataset,
                             x = TRUE, y = TRUE)

## Make predictions
#-------------------------------------------------------------
## From Matrix
X_dev <- model.matrix(referenceranges_model)
LP_dev <- c(X_dev %*% coef(referenceranges_model))
PR_dev <- expit_fnc(LP_dev)

## Make Predictions df
referenceranges_preds <- data.frame(
  Y = development_dataset$Outcome,
  Predicted_Risks = PR_dev
)

################################################################################
## Apparent Performance
################################################################################
## Brier, AUC, Calibration + CIs
#---------------------------------
referenceranges_target_measures <- predictive.performance.function(predictions = referenceranges_preds)

## R2 with Bootstrap CIs (Note: takes a while)
#------------------------------------
set.seed(123)
referenceranges_target_measures <- add_r2(referenceranges_target_measures, referenceranges_preds, R = B_r2)

## Sense Check
referenceranges_model$stats["R2"]
referenceranges_target_measures$R2N


################################################################################
## Internally Validate
################################################################################
set.seed(123456)
referenceranges_validate <- validate(referenceranges_model, B = 1000, method = "boot")
print(referenceranges_validate)

referenceranges_optimism_measures <- optimism_table(referenceranges_validate)


###############################################################################
## Calibration Plots at Development
###############################################################################
calibration_plots(PR_dev, development_dataset$Outcome,
                  "ReferenceRanges_Development_Calibration", fig_dir)


################################################################################
#### External VALIDATION ####
################################################################################

## Reference values in the validation data
reference_values_validation <- validation_dataset %>% group_by(ga_group, ma_group) %>%
  summarise(
    Temp_groupmean = mean(Temp, na.rm = TRUE),
    Temp_groupmedian = median(Temp, na.rm = TRUE),
    Pulse_groupmean = mean(Pulse, na.rm = TRUE),
    Pulse_groupmedian = median(Pulse, na.rm = TRUE),
    SystolicBP_groupmean = mean(SystolicBP, na.rm = TRUE),
    SystolicBP_groupmedian = median(SystolicBP, na.rm = TRUE),
    DiastolicBP_groupmean = mean(DiastolicBP, na.rm = TRUE),
    DiastolicBP_groupmedian = median(DiastolicBP, na.rm = TRUE),
    O2Saturations_groupmean = mean(O2Saturations, na.rm = TRUE),
    O2Saturations_groupmedian = median(O2Saturations, na.rm = TRUE),
    Resps_groupmean = mean(Resps, na.rm = TRUE),
    Resps_groupmedian = median(Resps, na.rm = TRUE),
    .groups = "drop"
  )

## Fit model to obtain matrix
referenceranges_val_model <- lrm(Outcome ~
                                   rcs(imd_score, 3) +
                                   rcs(ga, 3) +
                                   maternalage +
                                   BMI +
                                   rcs(Pulse_meanimp, 3) +
                                   rcs(Temp_meanimp, 3) +
                                   rcs(DiastolicBP_meanimp, 3) +
                                   rcs(SystolicBP_meanimp, 3) +
                                   rcs(O2Saturations_meanimp, 3) +
                                   rcs(Resps_meanimp, 3) +
                                   rcs(Gravidity_total, 3) +
                                   Smoker +
                                   previous_cs +
                                   previous_earlypregnancyloss,
                                 data = validation_dataset, x = TRUE, y = TRUE)
# Obtain X matrix
X_val <- model.matrix(referenceranges_val_model)
LP_val <- c(X_val %*% coef(referenceranges_model))
PR_val <- expit_fnc(LP_val)

## Make Predictions df
referenceranges_val1_preds <- data.frame(
  Y = validation_dataset$Outcome,
  Predicted_Risks = PR_val
)

###############################################################################
## EXTERNAL VALIDATION REFERENCE RANGES
##############################################################################
##  Brier, AUC, Calibration Metrics
###--------------------------------------------------------
referenceranges_val_target_measures <- predictive.performance.function(predictions = referenceranges_val1_preds)

## R2 with 95% CI
###--------------------------------------------------------------
set.seed(123)
referenceranges_val_target_measures <- add_r2(referenceranges_val_target_measures, referenceranges_val1_preds, R = B_r2)

###############################################################################
## CALIBRATION CURVES
###############################################################################
calibration_plots(PR_val, validation_dataset$Outcome,
                  "ReferenceRanges_Validation_Calibration", fig_dir)


################################################################################
## EXTERNAL VALIDATION RE CALIBRATE
################################################################################
## Fit new LP
fit.val <- lrm(validation_dataset$Outcome ~ LP_val)
fit.val
recalibration_slope <- unname(coef(fit.val)[2])
recalibration_slope
referenceranges_coefficients <- coefficients(referenceranges_model)

## Multiply each of the coefficients by the calibration slope
LP_valnointadjusted <- referenceranges_val_model$x %*% (recalibration_slope * coefficients(referenceranges_model)[-1])
## New intercept
new.intercept <- lrm(validation_dataset$Outcome ~ LP_valnointadjusted)
new.intercept
## Update coefficient
referenceranges_updatedcoefficients <- coefficients(referenceranges_model) * recalibration_slope
referenceranges_updatedcoefficients[1] <- unname(coef(new.intercept)[1])
## Calculate new LP and Predictions
LP_val_updated <- c(referenceranges_val_model$x %*% referenceranges_updatedcoefficients[-1] + referenceranges_updatedcoefficients[1])
PR_val_updated <- expit_fnc(LP_val_updated)

# Predictions dataset
referenceranges_val2_preds <- data.frame(
  Y = validation_dataset$Outcome,
  Predicted_Risks = PR_val_updated
)

## Performance
referenceranges_val_target_measures_updated <- predictive.performance.function(predictions = referenceranges_val2_preds)

## Calibration curve after recalibration
calibration_plots(PR_val_updated, validation_dataset$Outcome,
                  "ReferenceRanges_ValidationUpdated_Calibration", fig_dir)


############################################################################
## Linear predictor distribution (validation)
############################################################################
# Prepare data
plot_data <- data.frame(
  LP      = LP_val,
  Outcome = factor(validation_dataset$Outcome, levels = c(0, 1),
                   labels = c("No SMM within 48 hours", "SMM within 48 hours"))
)

# Summary statistics
stats_by_group <- plot_data %>%
  group_by(Outcome) %>%
  summarise(
    Mean   = round(mean(LP), 2),
    Median = round(median(LP), 2),
    SD     = round(sd(LP), 2),
    IQR_lo = round(quantile(LP, 0.25), 2),
    IQR_hi = round(quantile(LP, 0.75), 2),
    .groups = "drop"
  )

# Build annotation string for each group
ann_text <- stats_by_group %>%
  mutate(label = paste0(
    Outcome, ":\n",
    "  Mean = ",   Mean,   "\n",
    "  Median = ", Median, "\n",
    "  SD = ",     SD,     "\n",
    "  IQR = ",    IQR_lo, " to ", IQR_hi
  )) %>%
  pull(label) %>%
  paste(collapse = "\n\n")

# Plot 1: Overall LP distribution
overall_stats <- plot_data %>%
  summarise(
    Mean   = round(mean(LP), 2),
    Median = round(median(LP), 2),
    SD     = round(sd(LP), 2),
    IQR_lo = round(quantile(LP, 0.25), 2),
    IQR_hi = round(quantile(LP, 0.75), 2)
  )

overall_ann <- paste0(
  "Mean = ",   overall_stats$Mean,   "\n",
  "Median = ", overall_stats$Median, "\n",
  "SD = ",     overall_stats$SD,     "\n",
  "IQR = ",    overall_stats$IQR_lo, " to ", overall_stats$IQR_hi
)

p1 <- ggplot(plot_data, aes(x = LP)) +
  geom_histogram(aes(y = after_stat(density)),
                 binwidth = 0.3, fill = "#5B7FA6", colour = "black", alpha = 0.6) +
  geom_density(colour = "#5B7FA6", linewidth = 0.8) +
  annotate("text", x = Inf, y = Inf, label = overall_ann,
           hjust = 1.05, vjust = 1.05, size = 3, family = "mono") +
  labs(x = "Linear predictor value", y = "Density") +
  theme_classic()

# Plot 2: LP distribution by outcome
p2 <- ggplot(plot_data, aes(x = LP, fill = Outcome, colour = Outcome)) +
  geom_histogram(aes(y = after_stat(density)),
                 binwidth = 0.3, alpha = 0.4, colour = "black",
                 position = "identity") +
  geom_density(linewidth = 0.8, alpha = 0) +
  scale_fill_manual(values  = c("No SMM within 48 hours" = "#1F4E8C",
                                "SMM within 48 hours"    = "#8B4513")) +
  scale_colour_manual(values = c("No SMM within 48 hours" = "#1F4E8C",
                                 "SMM within 48 hours"    = "#8B4513")) +
  annotate("text", x = Inf, y = Inf, label = ann_text,
           hjust = 1.05, vjust = 1.05, size = 3, family = "mono") +
  labs(x = "Linear predictor value", y = "Density", fill = NULL, colour = NULL) +
  theme_classic() +
  theme(legend.position = "bottom")

# Combine panels
combined_plot <- p1 + p2 +
  plot_annotation(
    caption = "SD = standard deviation; IQR = interquartile range"
  )

save_figure(combined_plot, "ReferenceRanges_ExternalValidation_LP_Distribution", fig_dir, width = 12, height = 6)


################################################################################
## Decision Curve
################################################################################
# Net Benefit and Decision curve
prob_t <- seq(0.1, 1, 0.05)
dca(Outcome ~ PR_val_updated,
    data = validation_dataset,
    thresholds = prob_t)

####### adjust the curve using ggplot
prob_t <- c(0, 0.02, seq(0, 0.2, 0.02))
dca_val <- dca(Outcome ~ PR_val_updated,
               data = validation_dataset,
               thresholds = prob_t,
               label = list(PR_val_updated = "Prediction Model")) %>%
  plot(smooth = FALSE) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.title.x = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        legend.text = element_text(size = 15),
        axis.text = element_text(size = 12)) +
  geom_line(linewidth = 1) + scale_x_continuous(breaks = c(prob_t)) +
  scale_y_continuous(breaks = seq(0, 0.7, 0.001))

save_figure(dca_val, "ReferenceRanges_ValidationUpdated_DCS", fig_dir, width = 8, height = 4)

# Interpretation: Red line drops off immediately
## If the disease is rare (1%), treating everyone is a bad strategy
## Treating 99 healthy people for every 1 sick person you find.
## The "harm" of those 99 false positives quickly outweighs the benefit.

##  Blue line above green up to threshold of 5-10%
## Better than treat all
## After 10%, essentially same as treat no one
## Clinically only useful if doctors are treating at low risk levels


################################################################################
## Plots of observed vital signs vs reference values
################################################################################
### Development
SystolicBP_Dev_RefRange <- reference_value_plot(development_dataset, "SystolicBP", "Systolic Blood Pressure",
                                                "Systolic Blood Pressure (mmHg)", "Development")
DiastolicBP_Dev_RefRange <- reference_value_plot(development_dataset, "DiastolicBP", "Diastolic Blood Pressure",
                                                 "Diastolic Blood Pressure (mmHg)", "Development")
Temp_Dev_RefRange <- reference_value_plot(development_dataset %>% filter(Temp < 42), "Temp", "Temperature",
                                          "Temperature (°C)", "Development")
Resps_Dev_RefRange <- reference_value_plot(development_dataset, "Resps", "Respiration",
                                           "Respiration Rate (Breaths per minute)", "Development")
O2Saturations_Dev_RefRange <- reference_value_plot(development_dataset, "O2Saturations", "O2 Saturations",
                                                   "O2 Saturations (%)", "Development")
Pulse_Dev_RefRange <- reference_value_plot(development_dataset, "Pulse", "Pulse",
                                           "Pulse (Beats per Minute)", "Development")

### Validation
SystolicBP_Val_RefRange <- reference_value_plot(validation_dataset, "SystolicBP", "Systolic Blood Pressure",
                                                "Systolic Blood Pressure (mmHg)", "Validation")
DiastolicBP_Val_RefRange <- reference_value_plot(validation_dataset, "DiastolicBP", "Diastolic Blood Pressure",
                                                 "Diastolic Blood Pressure (mmHg)", "Validation")
Temp_Val_RefRange <- reference_value_plot(validation_dataset %>% filter(Temp < 42), "Temp", "Temperature",
                                          "Temperature (°C)", "Validation")
Resps_Val_RefRange <- reference_value_plot(validation_dataset, "Resps", "Respiration",
                                           "Respiration Rate (Breaths per minute)", "Validation")
O2Saturations_Val_RefRange <- reference_value_plot(validation_dataset, "O2Saturations", "O2 Saturations",
                                                   "O2 Saturations (%)", "Validation")
Pulse_Val_RefRange <- reference_value_plot(validation_dataset, "Pulse", "Pulse",
                                           "Pulse (Beats per Minute)", "Validation")

## SAVE
save_figure(SystolicBP_Dev_RefRange, "ReferenceRanges_Scatter_Dev_Systolic", fig_dir, width = 8, height = 4)
save_figure(DiastolicBP_Dev_RefRange, "ReferenceRanges_Scatter_Dev_Diastolic", fig_dir, width = 8, height = 4)
save_figure(Temp_Dev_RefRange, "ReferenceRanges_Scatter_Dev_Temp", fig_dir, width = 8, height = 4)
save_figure(Resps_Dev_RefRange, "ReferenceRanges_Scatter_Dev_Resps", fig_dir, width = 8, height = 4)
save_figure(O2Saturations_Dev_RefRange, "ReferenceRanges_Scatter_Dev_O2Saturations", fig_dir, width = 8, height = 4)
save_figure(Pulse_Dev_RefRange, "ReferenceRanges_Scatter_Dev_Pulse", fig_dir, width = 8, height = 4)

save_figure(SystolicBP_Val_RefRange, "ReferenceRanges_Scatter_Validation_Systolic", fig_dir, width = 8, height = 4)
save_figure(DiastolicBP_Val_RefRange, "ReferenceRanges_Scatter_Validation_Diastolic", fig_dir, width = 8, height = 4)
save_figure(Temp_Val_RefRange, "ReferenceRanges_Scatter_Validation_Temp", fig_dir, width = 8, height = 4)
save_figure(Resps_Val_RefRange, "ReferenceRanges_Scatter_Validation_Resps", fig_dir, width = 8, height = 4)
save_figure(O2Saturations_Val_RefRange, "ReferenceRanges_Scatter_Validation_O2Saturations", fig_dir, width = 8, height = 4)
save_figure(Pulse_Val_RefRange, "ReferenceRanges_Scatter_Validation_Pulse", fig_dir, width = 8, height = 4)


################################################################################
## SAVE TABLES
################################################################################
## Numbers per group
dev_n_pergroup <- as.data.frame.matrix(table(development_dataset$ma_group, development_dataset$ga_group)) %>%
  rownames_to_column("ma_group")
val_n_pergroup <- as.data.frame.matrix(table(validation_dataset$ma_group, validation_dataset$ga_group)) %>%
  rownames_to_column("ma_group")

write.csv(reference_values, file.path(tables_dir, "ReferenceRanges_Development_ReferenceValues.csv"), row.names = FALSE)
write.csv(dev_n_pergroup, file.path(tables_dir, "ReferenceRanges_Development_NumbersPerGroup.csv"), row.names = FALSE)
write.csv(referenceranges_target_measures, file.path(tables_dir, "ReferenceRanges_ApparentPerformance.csv"), row.names = FALSE)
write.csv(referenceranges_optimism_measures, file.path(tables_dir, "ReferenceRanges_InternalValidation.csv"), row.names = FALSE)
write.csv(reference_values_validation, file.path(tables_dir, "ReferenceRanges_Validation_ReferenceValues.csv"), row.names = FALSE)
write.csv(val_n_pergroup, file.path(tables_dir, "ReferenceRanges_Validation_NumbersPerGroup.csv"), row.names = FALSE)
write.csv(referenceranges_val_target_measures, file.path(tables_dir, "ReferenceRanges_ExternalValidation.csv"), row.names = FALSE)
write.csv(referenceranges_val_target_measures_updated, file.path(tables_dir, "ReferenceRanges_ExternalValidationUpdated.csv"), row.names = FALSE)

## Coefficients
write.csv(data.frame(term = names(referenceranges_coefficients),
                     dev_coefficient = unname(referenceranges_coefficients),
                     val_updated_coefficient = unname(referenceranges_updatedcoefficients)),
          file.path(tables_dir, "ReferenceRanges_Coefficients.csv"), row.names = FALSE)

## Predictions (patient level)
write.csv(referenceranges_preds, file.path(tables_dir, "ReferenceRanges_Predictions_Development.csv"), row.names = FALSE)
write.csv(referenceranges_val1_preds, file.path(tables_dir, "ReferenceRanges_Predictions_Validation.csv"), row.names = FALSE)
write.csv(referenceranges_val2_preds, file.path(tables_dir, "ReferenceRanges_Predictions_ValidationUpdated.csv"), row.names = FALSE)
