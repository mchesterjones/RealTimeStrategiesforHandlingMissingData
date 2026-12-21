################################################################################
### 02 Regression imputation
################################################################################
## Missing vital signs predicted from the other variables, then used in the
## outcome model. Development, internal validation, external validation and
## recalibration. Run via run_all.R (needs 00_prepare_data.R).

fig_dir <- figures_ri_dir

data_ri <- development_dataset

################################################################################
## 2.1 Models for predicting each vital sign
################################################################################
## # create the distribution object
dd <- datadist(data_ri)
options(datadist = 'dd')

## NOTE: models were developed in earlier programs including non-linearity checks

# Resps
model_Resps <- lm(Resps ~
                    rcs(imd_score, 3) +
                    BMI +
                    maternalage +
                    rcs(ga, 3) +
                    rcs(Pulse_CompletewithImputation, 3) +
                    rcs(SystolicBP_CompletewithImputation, 3) +
                    rcs(DiastolicBP_CompletewithImputation, 3) +
                    O2Saturations_CompletewithImputation +
                    rcs(Temp_CompletewithImputation, 3),
                  data = data_ri)

## Pulse
model_Pulse <- lm(Pulse ~
                    BOOKING_Pulse +
                    rcs(imd_score, 3) +
                    rcs(BMI, 3) +
                    rcs(maternalage, 3) +
                    rcs(ga, 3) +
                    Resps_CompletewithImputation +
                    rcs(SystolicBP_CompletewithImputation, 3) +
                    rcs(DiastolicBP_CompletewithImputation, 3) +
                    O2Saturations_CompletewithImputation +
                    rcs(Temp_CompletewithImputation, 3),
                  data = data_ri)

## Temp
model_Temp <- lm(Temp ~
                   rcs(imd_score, 3) +
                   rcs(ga, 3) +
                   maternalage +
                   BMI +
                   Resps_CompletewithImputation +   
                   rcs(SystolicBP_CompletewithImputation, 3) +
                   rcs(DiastolicBP_CompletewithImputation, 3) +
                   O2Saturations_CompletewithImputation +
                   rcs(Pulse_CompletewithImputation, 3),
                 data = data_ri)

## O2Sats
model_O2Saturations <- lm(O2Saturations ~
                            rcs(ga, 3) +
                            BMI +
                            rcs(maternalage, 4) +
                            rcs(imd_score, 3) +
                            Resps_CompletewithImputation +
                            rcs(SystolicBP_CompletewithImputation, 3) +
                            rcs(DiastolicBP_CompletewithImputation, 3) +
                            rcs(Pulse_CompletewithImputation, 3) +
                            rcs(Temp_CompletewithImputation, 3),
                          data = data_ri)
## Diastolic
model_DiastolicBP <- lm(DiastolicBP ~
                          BOOKING_DiastolicBP +
                          rcs(imd_score, 3) +
                          history_MedicalDiagnosis_Hypertension +
                          rcs(ga, 3) +
                          rcs(BMI, 3) +
                          rcs(maternalage, 3) +
                          Resps_CompletewithImputation +   
                          SystolicBP_CompletewithImputation +
                          O2Saturations_CompletewithImputation +
                          rcs(Pulse_CompletewithImputation, 3) +
                          rcs(Temp_CompletewithImputation, 3),
                        data = data_ri)

# Systolic
model_SystolicBP <- lm(SystolicBP ~
                         BOOKING_SystolicBP +
                         rcs(imd_score, 3) +
                         history_MedicalDiagnosis_Hypertension +
                         rcs(ga, 3) +
                         rcs(BMI, 3) +
                         rcs(maternalage, 3) +
                         Resps_CompletewithImputation +   
                         DiastolicBP_CompletewithImputation +
                         O2Saturations_CompletewithImputation +
                         rcs(Pulse_CompletewithImputation, 3) +
                         rcs(Temp_CompletewithImputation, 3),
                       data = data_ri)


################################################################################
# Regression imputation Predictions
################################################################################
# create the distribution object for first predictions
dd <- datadist(data_ri)
options(datadist = 'dd')

data_ri$pred_Resps <- predict(model_Resps, newdata = data_ri)
data_ri$pred_Pulse <- predict(model_Pulse, newdata = data_ri)
data_ri$pred_Temp <- predict(model_Temp, newdata = data_ri)
data_ri$pred_O2Saturations <- predict(model_O2Saturations, newdata = data_ri)
data_ri$pred_SystolicBP <- predict(model_SystolicBP, newdata = data_ri)
data_ri$pred_DiastolicBP <- predict(model_DiastolicBP, newdata = data_ri)

data_ri <- data_ri %>%
  mutate(
    Resps_ri = coalesce(Resps, pred_Resps),
    Pulse_ri = coalesce(Pulse, pred_Pulse),
    Temp_ri = coalesce(Temp, pred_Temp),
    O2Saturations_ri = coalesce(O2Saturations, pred_O2Saturations),
    SystolicBP_ri = coalesce(SystolicBP, pred_SystolicBP),
    DiastolicBP_ri = coalesce(DiastolicBP, pred_DiastolicBP))

## Have to reset
dd <- datadist(data_ri)     # create the distribution object
options(datadist = 'dd')


################################################################################
## Build Model
################################################################################
## NOTE: model comparisons and development in earlier versions
model_ri <- lrm(Outcome ~
                  imd_score +
                  maternalage +
                  BMI +
                  rcs(ga, 3) +
                  rcs(Pulse_ri, 3) +
                  rcs(Temp_ri, 3) +
                  rcs(SystolicBP_ri, 3) +
                  rcs(DiastolicBP_ri, 3) +
                  rcs(Resps_ri, 3) +
                  rcs(O2Saturations_ri, 3) +
                  previous_cs + previous_earlypregnancyloss + Smoker,
                x = TRUE, y = TRUE, data = data_ri)
model_ri

## Make predictions
#-------------------------------------------------
## From Matrix
X_dev <- model.matrix(model_ri)
LP_ri_dev <- c(X_dev %*% coef(model_ri))
PR_ri_dev <- expit_fnc(LP_ri_dev)

## Make Predictions df
ri_preds <- data.frame(
  Y = data_ri$Outcome,
  Predicted_Risks = PR_ri_dev
)

################################################################################
## Apparent Performance Regression Imputation
################################################################################
ri_target_measures <- predictive.performance.function(predictions = ri_preds)

## R2
set.seed(123)
ri_target_measures <- add_r2(ri_target_measures, ri_preds, R = B_r2)

## Sense check R2
model_ri$stats["R2"]
ri_target_measures$R2N


################################################################################
## Internal Validation - Regression Imputation
################################################################################
set.seed(123456)
ri_validate <- validate(model_ri, B = 500, method = "boot")
print(ri_validate)

ri_optimism_measures <- optimism_table(ri_validate)


################################################################################
# Development Calibration curve
################################################################################
calibration_plots(PR_ri_dev, data_ri$Outcome,
                  "RI_Development_Calibration", fig_dir)


################################################################################
## External Validation
################################################################################

## Predictors missing values estimated with regression model
#---------------------------------------------------------------
dd <- datadist(validation_dataset)
options(datadist = 'dd')

validation_dataset$pred_Resps <- predict(model_Resps, newdata = validation_dataset)
validation_dataset$pred_Pulse <- predict(model_Pulse, newdata = validation_dataset)
validation_dataset$pred_Temp <- predict(model_Temp, newdata = validation_dataset)
validation_dataset$pred_O2Saturations <- predict(model_O2Saturations, newdata = validation_dataset)
validation_dataset$pred_SystolicBP <- predict(model_SystolicBP, newdata = validation_dataset)
validation_dataset$pred_DiastolicBP <- predict(model_DiastolicBP, newdata = validation_dataset)

validation_dataset <- validation_dataset %>%
  mutate(
    Resps_ri = coalesce(Resps, pred_Resps),
    Pulse_ri = coalesce(Pulse, pred_Pulse),
    Temp_ri = coalesce(Temp, pred_Temp),
    O2Saturations_ri = coalesce(O2Saturations, pred_O2Saturations),
    SystolicBP_ri = coalesce(SystolicBP, pred_SystolicBP),
    DiastolicBP_ri = coalesce(DiastolicBP, pred_DiastolicBP))


################################################################################
## How well do the vital sign models predict each vital sign
################################################################################
## Only rows where the vital sign was observed are used.
ri_vital_dev_performance <- rbind(
  data.frame(Vital_Sign = "DiastolicBP", compute_metrics(data_ri$DiastolicBP, data_ri$pred_DiastolicBP)),
  data.frame(Vital_Sign = "SystolicBP", compute_metrics(data_ri$SystolicBP, data_ri$pred_SystolicBP)),
  data.frame(Vital_Sign = "Temp", compute_metrics(data_ri$Temp, data_ri$pred_Temp)),
  data.frame(Vital_Sign = "O2Saturations", compute_metrics(data_ri$O2Saturations, data_ri$pred_O2Saturations)),
  data.frame(Vital_Sign = "Pulse", compute_metrics(data_ri$Pulse, data_ri$pred_Pulse)),
  data.frame(Vital_Sign = "Resps", compute_metrics(data_ri$Resps, data_ri$pred_Resps))
)

ri_vital_val_performance <- rbind(
  data.frame(Vital_Sign = "DiastolicBP", compute_metrics(validation_dataset$DiastolicBP, validation_dataset$pred_DiastolicBP)),
  data.frame(Vital_Sign = "SystolicBP", compute_metrics(validation_dataset$SystolicBP, validation_dataset$pred_SystolicBP)),
  data.frame(Vital_Sign = "Temp", compute_metrics(validation_dataset$Temp, validation_dataset$pred_Temp)),
  data.frame(Vital_Sign = "O2Saturations", compute_metrics(validation_dataset$O2Saturations, validation_dataset$pred_O2Saturations)),
  data.frame(Vital_Sign = "Pulse", compute_metrics(validation_dataset$Pulse, validation_dataset$pred_Pulse)),
  data.frame(Vital_Sign = "Resps", compute_metrics(validation_dataset$Resps, validation_dataset$pred_Resps))
)


################################################################################
## External validation and performance without any adjusting
################################################################################
## Fit model to obtain matrix
ri_val_model <- lrm(Outcome ~
                      imd_score +
                      maternalage +
                      BMI +
                      rcs(ga, 3) +
                      rcs(Pulse_ri, 3) +
                      rcs(Temp_ri, 3) +
                      rcs(SystolicBP_ri, 3) +
                      rcs(DiastolicBP_ri, 3) +
                      rcs(Resps_ri, 3) +
                      rcs(O2Saturations_ri, 3) +
                      previous_cs + previous_earlypregnancyloss + Smoker,
                    data = validation_dataset, x = TRUE, y = TRUE)
# Obtain X matrix
X_val <- model.matrix(ri_val_model)
LP_ri_val <- c(X_val %*% coef(model_ri))
PR_ri_val <- expit_fnc(LP_ri_val)

## Make Predictions df
ri_val1_preds <- data.frame(
  Y = validation_dataset$Outcome,
  Predicted_Risks = PR_ri_val
)

################################################################################
## EXTERNAL VALIDATION Regression Imputation
################################################################################
## Predictive performance
ri_val_target_measures <- predictive.performance.function(predictions = ri_val1_preds)

## R2
set.seed(123)
ri_val_target_measures <- add_r2(ri_val_target_measures, ri_val1_preds, R = B_r2)

## Calibration curve on External validation set
calibration_plots(PR_ri_val, validation_dataset$Outcome,
                  "RI_Validation_Calibration", fig_dir)


################################################################################
## EXTERNAL VALIDATION RE CALIBRATE
################################################################################
## Fit new LP
fit.val <- lrm(validation_dataset$Outcome ~ LP_ri_val)
fit.val
recalibration_slope <- unname(coef(fit.val)[2])
recalibration_slope
ri_coefficients <- coefficients(model_ri)

## Multiply each of the coefficients by the calibration slope
LP_ri_valnointadjusted <- ri_val_model$x %*% (recalibration_slope * coefficients(model_ri)[-1])
## New intercept
new.intercept <- lrm(validation_dataset$Outcome ~ LP_ri_valnointadjusted)
new.intercept
## Update coefficient
ri_updatedcoefficients <- coefficients(model_ri) * recalibration_slope
ri_updatedcoefficients[1] <- unname(coef(new.intercept)[1])
## Calculate new LP and Predictions
LP_ri_val_updated <- c(ri_val_model$x %*% ri_updatedcoefficients[-1] + ri_updatedcoefficients[1])
PR_ri_val_updated <- expit_fnc(LP_ri_val_updated)

# Predictions dataset
ri_val2_preds <- data.frame(
  Y = validation_dataset$Outcome,
  Predicted_Risks = PR_ri_val_updated
)

## Performance
ri_val_target_measures_updated <- predictive.performance.function(predictions = ri_val2_preds)

## Calibration curve after recalibration
calibration_plots(PR_ri_val_updated, validation_dataset$Outcome,
                  "RI_ValidationUpdated_Calibration", fig_dir)


################################################################################
## Plots for predictions of vital signs from Dev Data
################################################################################
## Create smaller dataframes with no nas
sys_df <- data_ri %>% filter(!is.na(SystolicBP)) %>%
  select(SystolicBP, pred_SystolicBP) %>% distinct()
dia_df <- data_ri %>% filter(!is.na(DiastolicBP)) %>%
  select(DiastolicBP, pred_DiastolicBP) %>% distinct()
temp_df <- data_ri %>% filter(!is.na(Temp)) %>%
  select(Temp, pred_Temp) %>% distinct()
resps_df <- data_ri %>% filter(!is.na(Resps)) %>%
  select(Resps, pred_Resps) %>% distinct()
pulse_df <- data_ri %>% filter(!is.na(Pulse)) %>%
  select(Pulse, pred_Pulse) %>% distinct()
spo2_df <- data_ri %>% filter(!is.na(O2Saturations)) %>%
  select(O2Saturations, pred_O2Saturations) %>% distinct()

## Scatter plots
p1 <- plot_imputation(sys_df, "SystolicBP", "pred_SystolicBP", "Systolic BP", "(mmHg)", "Development")
p2 <- plot_imputation(dia_df, "DiastolicBP", "pred_DiastolicBP", "Diastolic BP", "(mmHg)", "Development")
p3 <- plot_imputation(temp_df, "Temp", "pred_Temp", "Temperature", "(°C)", "Development")
p4 <- plot_imputation(resps_df, "Resps", "pred_Resps", "Respiratory Rate", "(breaths/min)", "Development")
p5 <- plot_imputation(spo2_df, "O2Saturations", "pred_O2Saturations", "O2 Saturations", "(%)", "Development")
p6 <- plot_imputation(pulse_df, "Pulse", "pred_Pulse", "Pulse", "(BPM)", "Development")

save_figure(p1, "RI_Scatter_Development_Systolic", fig_dir, width = 8, height = 4)
save_figure(p2, "RI_Scatter_Development_Diastolic", fig_dir, width = 8, height = 4)
save_figure(p3, "RI_Scatter_Development_Temp", fig_dir, width = 8, height = 4)
save_figure(p4, "RI_Scatter_Development_Resps", fig_dir, width = 8, height = 4)
save_figure(p5, "RI_Scatter_Development_O2Saturations", fig_dir, width = 8, height = 4)
save_figure(p6, "RI_Scatter_Development_Pulse", fig_dir, width = 8, height = 4)

## Density plots
p_sys   <- plot_density_comparison(sys_df, "SystolicBP", "pred_SystolicBP", "Systolic BP", "(mmHg)")
p_dia   <- plot_density_comparison(dia_df, "DiastolicBP", "pred_DiastolicBP", "Diastolic BP", "(mmHg)")
p_temp  <- plot_density_comparison(temp_df, "Temp", "pred_Temp", "Temperature", "(°C)")
p_resp  <- plot_density_comparison(resps_df, "Resps", "pred_Resps", "Respiratory Rate", "(breaths/min)")
p_o2    <- plot_density_comparison(spo2_df, "O2Saturations", "pred_O2Saturations", "Oxygen Saturations", "(%)")
p_pulse <- plot_density_comparison(pulse_df, "Pulse", "pred_Pulse", "Pulse", "(BPM)")

save_figure(p_sys, "RI_systolic_density", fig_dir, width = 8, height = 4)
save_figure(p_dia, "RI_diastolic_density", fig_dir, width = 8, height = 4)
save_figure(p_temp, "RI_temp_density", fig_dir, width = 8, height = 4)
save_figure(p_resp, "RI_resp_density", fig_dir, width = 8, height = 4)
save_figure(p_o2, "RI_o2_density", fig_dir, width = 8, height = 4)
save_figure(p_pulse, "RI_pulse_density", fig_dir, width = 8, height = 4)


################################################################################
## Plots for predictions on validation
################################################################################
## Create smaller dataframes with no nas
sys_df <- validation_dataset %>% filter(!is.na(SystolicBP)) %>%
  select(SystolicBP, pred_SystolicBP) %>% distinct()
dia_df <- validation_dataset %>% filter(!is.na(DiastolicBP)) %>%
  select(DiastolicBP, pred_DiastolicBP) %>% distinct()
temp_df <- validation_dataset %>% filter(!is.na(Temp)) %>%
  select(Temp, pred_Temp) %>% distinct()
resps_df <- validation_dataset %>% filter(!is.na(Resps)) %>%
  select(Resps, pred_Resps) %>% distinct()
pulse_df <- validation_dataset %>% filter(!is.na(Pulse)) %>%
  select(Pulse, pred_Pulse) %>% distinct()
spo2_df <- validation_dataset %>% filter(!is.na(O2Saturations)) %>%
  select(O2Saturations, pred_O2Saturations) %>% distinct()

## Scatter plots
v1 <- plot_imputation(sys_df, "SystolicBP", "pred_SystolicBP", "Systolic BP", "(mmHg)", "Validation")
v2 <- plot_imputation(dia_df, "DiastolicBP", "pred_DiastolicBP", "Diastolic BP", "(mmHg)", "Validation")
v3 <- plot_imputation(temp_df, "Temp", "pred_Temp", "Temperature", "(°C)", "Validation")
v4 <- plot_imputation(resps_df, "Resps", "pred_Resps", "Respiratory Rate", "(breaths/min)", "Validation")
v5 <- plot_imputation(spo2_df, "O2Saturations", "pred_O2Saturations", "O2 Saturations", "(%)", "Validation")
v6 <- plot_imputation(pulse_df, "Pulse", "pred_Pulse", "Pulse", "(BPM)", "Validation")

save_figure(v1, "RI_Scatter_Validation_Systolic", fig_dir, width = 8, height = 4)
save_figure(v2, "RI_Scatter_Validation_Diastolic", fig_dir, width = 8, height = 4)
save_figure(v3, "RI_Scatter_Validation_Temp", fig_dir, width = 8, height = 4)
save_figure(v4, "RI_Scatter_Validation_Resps", fig_dir, width = 8, height = 4)
save_figure(v5, "RI_Scatter_Validation_O2Saturations", fig_dir, width = 8, height = 4)
save_figure(v6, "RI_Scatter_Validation_Pulse", fig_dir, width = 8, height = 4)

## Density plots
v_sys   <- plot_density_comparison(sys_df, "SystolicBP", "pred_SystolicBP", "Systolic BP", "(mmHg)")
v_dia   <- plot_density_comparison(dia_df, "DiastolicBP", "pred_DiastolicBP", "Diastolic BP", "(mmHg)")
v_temp  <- plot_density_comparison(temp_df, "Temp", "pred_Temp", "Temperature", "(°C)")
v_resp  <- plot_density_comparison(resps_df, "Resps", "pred_Resps", "Respiratory Rate", "(breaths/min)")
v_o2    <- plot_density_comparison(spo2_df, "O2Saturations", "pred_O2Saturations", "Oxygen Saturations", "(%)")
v_pulse <- plot_density_comparison(pulse_df, "Pulse", "pred_Pulse", "Pulse", "(BPM)")

save_figure(v_sys, "RI_systolic_density_val", fig_dir, width = 8, height = 4)
save_figure(v_dia, "RI_diastolic_density_val", fig_dir, width = 8, height = 4)
save_figure(v_temp, "RI_temp_density_val", fig_dir, width = 8, height = 4)
save_figure(v_resp, "RI_resps_density_val", fig_dir, width = 8, height = 4)
save_figure(v_o2, "RI_o2_density_val", fig_dir, width = 8, height = 4)
save_figure(v_pulse, "RI_pulse_density_val", fig_dir, width = 8, height = 4)


### Patchwork of Density Plots
#-------------------------------------------------
# Update limits
p_resp <- p_resp + xlim(12, 20)
p_o2 <- p_o2 + xlim(94, 100)
v_resp <- v_resp + xlim(12, 20)
v_o2 <- v_o2 + xlim(94, 100)

# Column titles
col_dev <- ggplot() +
  annotate("text", x = 0.5, y = 0.5, label = "Development", size = 6, fontface = "bold") +
  theme_void()

col_val <- ggplot() +
  annotate("text", x = 0.5, y = 0.5, label = "Validation", size = 6, fontface = "bold") +
  theme_void()

# Combine everything
patchwork_vitals <-
  (col_dev + col_val) +  # Top title row
  p_sys + v_sys +
  p_dia + v_dia +
  p_temp + v_temp +
  p_pulse + v_pulse +
  p_resp + v_resp +
  p_o2 + v_o2 +
  plot_layout(nrow = 7, ncol = 2, guides = "collect") &
  theme(
    plot.title = element_blank(),
    plot.subtitle = element_blank(),
    legend.position = "bottom"
  )

save_figure(patchwork_vitals, "RI_VitalSigns_Density", fig_dir, width = 8.5, height = 11)


################################################################################
## SAVE TABLES
################################################################################
write.csv(ri_target_measures, file.path(tables_dir, "RI_ApparentPerformance.csv"), row.names = FALSE)
write.csv(ri_optimism_measures, file.path(tables_dir, "RI_InternalValidation.csv"), row.names = FALSE)
write.csv(ri_val_target_measures, file.path(tables_dir, "RI_ExternalValidation.csv"), row.names = FALSE)
write.csv(ri_val_target_measures_updated, file.path(tables_dir, "RI_ExternalValidationUpdated.csv"), row.names = FALSE)
write.csv(ri_vital_dev_performance, file.path(tables_dir, "RI_VitalSignModels_DevelopmentPerformance.csv"), row.names = FALSE)
write.csv(ri_vital_val_performance, file.path(tables_dir, "RI_VitalSignModels_EVPerformance.csv"), row.names = FALSE)

## Coefficients: outcome model
write.csv(data.frame(term = names(ri_coefficients),
                     dev_coefficient = unname(ri_coefficients),
                     val_updated_coefficient = unname(ri_updatedcoefficients)),
          file.path(tables_dir, "RI_Coefficients.csv"), row.names = FALSE)

## Coefficients: vital sign models
ri_vital_coefficients <- rbind(
  data.frame(model = "DiastolicBP", term = names(coef(model_DiastolicBP)), coefficient = unname(coef(model_DiastolicBP))),
  data.frame(model = "SystolicBP", term = names(coef(model_SystolicBP)), coefficient = unname(coef(model_SystolicBP))),
  data.frame(model = "O2Saturations", term = names(coef(model_O2Saturations)), coefficient = unname(coef(model_O2Saturations))),
  data.frame(model = "Pulse", term = names(coef(model_Pulse)), coefficient = unname(coef(model_Pulse))),
  data.frame(model = "Resps", term = names(coef(model_Resps)), coefficient = unname(coef(model_Resps))),
  data.frame(model = "Temp", term = names(coef(model_Temp)), coefficient = unname(coef(model_Temp)))
)
write.csv(ri_vital_coefficients, file.path(tables_dir, "RI_VitalSignModels_Coefficients.csv"), row.names = FALSE)

## Predictions (patient level)
write.csv(ri_preds, file.path(tables_dir, "RI_Predictions_Development.csv"), row.names = FALSE)
write.csv(ri_val1_preds, file.path(tables_dir, "RI_Predictions_Validation.csv"), row.names = FALSE)
write.csv(ri_val2_preds, file.path(tables_dir, "RI_Predictions_ValidationUpdated.csv"), row.names = FALSE)
