################################################################################
### 03 Pattern sub-models
################################################################################
## A separate model for each of the four most common missing-data patterns,
## plus one model for all other patterns. Development, internal validation,
## external validation and recalibration. Run via run_all.R (needs
## 00_prepare_data.R).

fig_dir <- figures_psm_dir

####################################################################
## Submodel Dataset
####################################################################
## First need the columns
psm_data <- development_dataset %>% ungroup() %>% mutate(uniqueid = row_number())

pattern_vars <- c(
  "Temp", "Pulse", "SystolicBP", "DiastolicBP", "Resps", "O2Saturations",
  "maternalage", "BMI",
  "ga",
  "imd_score", "White",
  "Druguse", "Smoker", "Gravidity_total",
  "previous_cs", "previous_earlypregnancyloss",
  "Previous_Preg_SMM", "pre_existing_med")

data_patterns <- psm_data %>%
  mutate(
    across(
      all_of(pattern_vars),
      ~ !is.na(.),   # TRUE = observed, FALSE = missing
      .names = "{.col}"
    )
  )

## Pattern ID
data_patterns <- data_patterns %>%
  unite(
    "pattern_id",
    all_of(pattern_vars),
    sep = "_",
    remove = FALSE
  )

## Pattern summary
pattern_summary <- data_patterns %>%
  group_by(pattern_id) %>%
  summarise(
    n_obs = n(),
    events_48h = sum(n_within_48h, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(n_obs))

pattern_summary %>% print(n = 100)

## Rank each of them
pattern_summary <- pattern_summary %>% arrange(desc(n_obs)) %>% mutate(patternrank = row_number())
## Join entity ID and Pattern ID
patterns_ids <- data_patterns %>% select(uniqueid, pattern_id)
patterns_ids <- left_join(patterns_ids, pattern_summary, by = "pattern_id")
## Join with development_dataset and filter out
psm_data <- left_join(psm_data, patterns_ids, by = "uniqueid")

## Create pattern datasets
psm_data_1 <- psm_data %>% filter(patternrank == 1)
psm_data_2 <- psm_data %>%
  filter(patternrank == 2) %>%
  select(-c("Resps", "O2Saturations", "SystolicBP", "DiastolicBP", "Temp", ends_with("_CompletewithImputation")))
psm_data_3 <- psm_data %>%
  filter(patternrank == 3) %>%
  select(-c("Resps", "O2Saturations", "Temp", ends_with("_CompletewithImputation")))
psm_data_4 <- psm_data %>%
  filter(patternrank == 4) %>%
  ## FLAG: columns dropped as for patterns 2 and 3 (datadist fails on all-missing Pulse)
  select(-c("Resps", "O2Saturations", "Pulse", "Temp", ends_with("_CompletewithImputation")))

psm_data_remaining <- psm_data %>% filter(patternrank > 4)

###############################################################################
## Gestational age patterns
##############################################################################
ga_observation_data <- psm_data %>% select(ga, patternrank) %>%
  mutate(pattern = case_when(patternrank == 1 ~ "Pattern 1: All Observed",
                             patternrank == 2 ~ "Pattern 2: Pulse only",
                             patternrank == 3 ~ "Pattern 3: Pulse, SBP, DBP",
                             patternrank == 4 ~ "Pattern 4: SBP, DBP only",
                             TRUE ~ "Pattern 5: Other"))
ga_observation_summary <- ga_observation_data %>%
  group_by(pattern) %>%
  summarise(
    ga_mean = mean(ga),
    ga_med = median(ga),
    ga_min = min(ga),
    ga_max = max(ga)
  )

# Number of women per pattern
ga_observation_summary$N <- c(
  length(unique(psm_data_1$EntityID)),
  length(unique(psm_data_2$EntityID)),
  length(unique(psm_data_3$EntityID)),
  length(unique(psm_data_4$EntityID)),
  length(unique(psm_data_remaining$EntityID))
)

## Box plot distinct
ga_patternplot_colour <- ggplot(ga_observation_data, aes(x = pattern, y = ga, fill = pattern)) +
  scale_y_continuous(breaks = seq(0, 300, 50)) +
  geom_boxplot() +
  labs(
    y = "Gestation age of observation (days)",
    x = "Pattern",
    caption = "Observation time date converted to gestational age from estimated date of delivery at Development Hospital"
  ) +
  theme_minimal() +
  theme(legend.position = "none")

save_figure(ga_patternplot_colour, "PSM_Development_BoxPlot_GA", fig_dir, width = 10, height = 4)

## Box plot BW
ga_patternplot_bw <- ggplot(ga_observation_data, aes(x = pattern, y = ga)) +
  scale_y_continuous(breaks = seq(0, 300, 50)) +
  geom_boxplot() +
  labs(
    y = "Gestation age of observation (days)",
    x = "Pattern",
    caption = "Observation time date converted to gestational age from estimated date of delivery at Development Hospital"
  ) +
  theme_minimal()

save_figure(ga_patternplot_bw, "PSM_Development_BoxPlotBW_GA", fig_dir, width = 10, height = 4)


####################################################################
### PSM MODEL 1 WHEN ALL IS OBSERVED
####################################################################
dd <- datadist(psm_data_1)     # create the distribution object
options(datadist = 'dd')
## NOTE: model building steps in drafts v0.2 and v0.1

psm_model_1 <- lrm(Outcome ~
                     ga +
                     rcs(imd_score, 3) +
                     Temp + Pulse +
                     rcs(DiastolicBP, 3) +
                     rcs(SystolicBP, 3) +
                     rcs(Resps, 3) +
                     rcs(O2Saturations, 3) +
                     rcs(maternalage, 3) +
                     BMI +
                     previous_earlypregnancyloss,
                   x = TRUE, y = TRUE, data = psm_data_1)
psm_model_1

####################################################################
## PSM Model 2
####################################################################
# Temp, SYSBP, DIA, O2, RESPS MISSING
dd <- datadist(psm_data_2)     # create the distribution object
options(datadist = 'dd')

psm_model_2 <- lrm(Outcome ~
                     maternalage +
                     imd_score +
                     BMI +
                     ga * rcs(Pulse, 3) +
                     Smoker +
                     previous_cs,
                   x = TRUE, y = TRUE, data = psm_data_2)
psm_model_2

####################################################################
## PSM Model 3
####################################################################
## Temp,  O2, RESPS MISSING
dd <- datadist(psm_data_3)     # create the distribution object
options(datadist = 'dd')

psm_model_3 <- lrm(Outcome ~
                     rcs(ga, 3) +
                     rcs(imd_score, 3) +
                     maternalage +
                     BMI +
                     Pulse +
                     DiastolicBP +
                     rcs(SystolicBP, 3) +
                     previous_cs,
                   x = TRUE, y = TRUE, data = psm_data_3)
psm_model_3

####################################################################
## PSM Model 4
####################################################################
## Temp, Pulse, O2, RESPS MISSING
dd <- datadist(psm_data_4)     # create the distribution object
options(datadist = 'dd')

psm_model_4 <- lrm(Outcome ~
                     ga +
                     maternalage +
                     BMI +
                     rcs(DiastolicBP, 3) +
                     rcs(SystolicBP, 3) +
                     rcs(imd_score, 3) +
                     Previous_Preg_SMM,
                   x = TRUE, y = TRUE, data = psm_data_4)
psm_model_4

####################################################################
## PSM Model 5
####################################################################
dd <- datadist(psm_data_remaining)     # create the distribution object
options(datadist = 'dd')

psm_model_5 <- lrm(Outcome ~
                     maternalage +
                     imd_score +
                     Temp_CompletewithImputation +
                     Pulse_CompletewithImputation +
                     DiastolicBP_CompletewithImputation +
                     SystolicBP_CompletewithImputation +
                     Resps_CompletewithImputation +
                     O2Saturations_CompletewithImputation,
                   x = TRUE, y = TRUE, data = psm_data_remaining)
psm_model_5


####################################################################
## PSM Model Predictions
####################################################################
## Predictions per model
psm_data_1$preds <- predict(psm_model_1, type = "fitted")
psm_data_2$preds <- predict(psm_model_2, type = "fitted")
psm_data_3$preds <- predict(psm_model_3, type = "fitted")
psm_data_4$preds <- predict(psm_model_4, type = "fitted")
psm_data_remaining$preds <- predict(psm_model_5, type = "fitted")
## Rename Predictions
psm_1 <- psm_data_1 %>% select(Outcome, preds) %>% rename(Y = Outcome, Predicted_Risks = preds)
psm_2 <- psm_data_2 %>% select(Outcome, preds) %>% rename(Y = Outcome, Predicted_Risks = preds)
psm_3 <- psm_data_3 %>% select(Outcome, preds) %>% rename(Y = Outcome, Predicted_Risks = preds)
psm_4 <- psm_data_4 %>% select(Outcome, preds) %>% rename(Y = Outcome, Predicted_Risks = preds)
psm_5 <- psm_data_remaining %>% select(Outcome, preds) %>% rename(Y = Outcome, Predicted_Risks = preds)
## Join into one dataframe
psm_preds <- rbind(psm_1, psm_2, psm_3, psm_4, psm_5)


################################################################################
## Apparent Performance per pattern
################################################################################
psm1_target_measures <- predictive.performance.function(predictions = psm_1) %>% mutate(Model = "Pattern 1")
psm2_target_measures <- predictive.performance.function(predictions = psm_2) %>% mutate(Model = "Pattern 2")
psm3_target_measures <- predictive.performance.function(predictions = psm_3) %>% mutate(Model = "Pattern 3")
psm4_target_measures <- predictive.performance.function(predictions = psm_4) %>% mutate(Model = "Pattern 4")
psm5_target_measures <- predictive.performance.function(predictions = psm_5) %>% mutate(Model = "Pattern 5")
psm_target_measures <- predictive.performance.function(predictions = psm_preds) %>% mutate(Model = "Pattern Sub Model(Overall)")

################################################################################
## R2 with 95% CIs per pattern (Note: takes a while)
################################################################################
set.seed(45672)
psm_target_measures <- add_r2(psm_target_measures, psm_preds, R = B_r2)
psm1_target_measures <- add_r2(psm1_target_measures, psm_1, R = B_r2)
psm2_target_measures <- add_r2(psm2_target_measures, psm_2, R = B_r2)
psm3_target_measures <- add_r2(psm3_target_measures, psm_3, R = B_r2)
psm4_target_measures <- add_r2(psm4_target_measures, psm_4, R = B_r2)
psm5_target_measures <- add_r2(psm5_target_measures, psm_5, R = B_r2)

## Sense check (Cox-Snell)
psm_model_1$stats[11]
psm1_target_measures$R2CS
psm_model_4$stats[11]
psm4_target_measures$R2CS
psm_model_5$stats[11]
psm5_target_measures$R2CS

###############################################################################
## JOIN ALL
##############################################################################
psm_apparent <- rbind(psm1_target_measures, psm2_target_measures, psm3_target_measures,
                      psm4_target_measures, psm5_target_measures, psm_target_measures)
psm_apparent %>% select(Model, ends_with("CI"), starts_with("R2"))


##################################################################################
# Calibration Plots - Development
##################################################################################
calibration_plots(psm_preds$Predicted_Risks, psm_preds$Y, "PSM_Development_Calibration", fig_dir)
calibration_plots(psm_1$Predicted_Risks, psm_1$Y, "PSM_P1_Development_Calibration", fig_dir)
calibration_plots(psm_2$Predicted_Risks, psm_2$Y, "PSM_P2_Development_Calibration", fig_dir)
calibration_plots(psm_3$Predicted_Risks, psm_3$Y, "PSM_P3_Development_Calibration", fig_dir)
calibration_plots(psm_4$Predicted_Risks, psm_4$Y, "PSM_P4_Development_Calibration", fig_dir)
calibration_plots(psm_5$Predicted_Risks, psm_5$Y, "PSM_P5_Development_Calibration", fig_dir)


##################################################################################
# Internal validation via bootstrapping
##################################################################################
set.seed(123)
psm1_validate <- validate(psm_model_1, method = "boot", B = 1000)
set.seed(234)
psm2_validate <- validate(psm_model_2, method = "boot", B = 1000)
set.seed(345)
psm3_validate <- validate(psm_model_3, method = "boot", B = 1000)
set.seed(456)
psm4_validate <- validate(psm_model_4, method = "boot", B = 1000)
set.seed(567)
psm5_validate <- validate(psm_model_5, method = "boot", B = 1000)

psm_optimism_measures <- rbind(
  data.frame(Model = "Pattern 1", optimism_table(psm1_validate)),
  data.frame(Model = "Pattern 2", optimism_table(psm2_validate)),
  data.frame(Model = "Pattern 3", optimism_table(psm3_validate)),
  data.frame(Model = "Pattern 4", optimism_table(psm4_validate)),
  data.frame(Model = "Pattern 5", optimism_table(psm5_validate))
)

## Performance in P5 suggests this model needs recalibration as slope < 0.95
## Shrink coefficients by the optimism-corrected slope
psm5_shrinkage <- psm5_validate["Slope", "index.corrected"]
psm5_shrinkage
psm5_shrunk_coefficients <- coefficients(psm_model_5)[-1] * psm5_shrinkage
psm5.lp.new <- psm_model_5$x %*% psm5_shrunk_coefficients

## Now re-calculate the intercept
dd <- datadist(psm_data_remaining)
options(datadist = "dd")

psm5.intercept.new <- glm(psm_data_remaining$Outcome ~ offset(psm5.lp.new), family = binomial)
psm5.intercept.new$coefficients[1]

## Final
psm5.final.lp <- coefficients(psm_model_5) * psm5_shrinkage
psm5.final.lp["Intercept"] <- unname(coef(psm5.intercept.new)[1])
psm5.final.lp

## Final development models
psm1.final.lp <- coefficients(psm_model_1)
psm2.final.lp <- coefficients(psm_model_2)
psm3.final.lp <- coefficients(psm_model_3)
psm4.final.lp <- coefficients(psm_model_4)


################################################################################
## External Validation
################################################################################

###############################################################################
## SET UP DATASETS
###############################################################################
psm_val_data <- validation_dataset %>%
  mutate(patternrank =
           case_when(!is.na(Pulse) & !is.na(Resps) & !is.na(O2Saturations) &
                       !is.na(SystolicBP) & !is.na(DiastolicBP) & !is.na(Temp) ~ 1,

                     !is.na(Pulse) & is.na(Resps) & is.na(O2Saturations) &
                       is.na(SystolicBP) & is.na(DiastolicBP) & is.na(Temp) ~ 2,

                     !is.na(Pulse) & is.na(Resps) & is.na(O2Saturations) &
                       !is.na(SystolicBP) & !is.na(DiastolicBP) & is.na(Temp) ~ 3,

                     is.na(Pulse) & is.na(Resps) & is.na(O2Saturations) &
                       !is.na(SystolicBP) & !is.na(DiastolicBP) & is.na(Temp) ~ 4,

                     TRUE ~ 5))

## Pattern summary
pattern_summary_val <- psm_val_data %>%
  group_by(patternrank) %>%
  summarise(
    n_obs = n(),
    events_48h = sum(n_within_48h, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(n_obs))

pattern_summary_val

## Create datasets
#-----------------------------------------------------------
psm1_val_data <- psm_val_data %>% filter(patternrank == 1)
psm2_val_data <- psm_val_data %>% filter(patternrank == 2)
psm3_val_data <- psm_val_data %>% filter(patternrank == 3)
psm4_val_data <- psm_val_data %>% filter(patternrank == 4)
psm5_val_data <- psm_val_data %>% filter(patternrank == 5)

## Gestational age patterns
ga_observation_data_val <- psm_val_data %>% select(ga, patternrank) %>%
  mutate(pattern = case_when(patternrank == 1 ~ "Pattern 1: All Observed",
                             patternrank == 2 ~ "Pattern 2: Pulse only",
                             patternrank == 3 ~ "Pattern 3: Pulse, SBP, DBP",
                             patternrank == 4 ~ "Pattern 4: SBP, DBP only",
                             TRUE ~ "Pattern 5: Other"))
ga_observation_summary_val <- ga_observation_data_val %>%
  group_by(pattern) %>%
  summarise(
    ga_mean = mean(ga),
    ga_med = median(ga),
    ga_min = min(ga),
    ga_max = max(ga)
  )

# Number of women per pattern
ga_observation_summary_val$N <- c(
  length(unique(psm1_val_data$EntityID)),
  length(unique(psm2_val_data$EntityID)),
  length(unique(psm3_val_data$EntityID)),
  length(unique(psm4_val_data$EntityID)),
  length(unique(psm5_val_data$EntityID))
)

## Box plot distinct
gaval_patternplot_colour <- ggplot(ga_observation_data_val, aes(x = pattern, y = ga, fill = pattern)) +
  scale_y_continuous(breaks = seq(0, 300, 50)) +
  geom_boxplot() +
  labs(
    y = "Gestation age of observation (days)",
    x = "Pattern",
    caption = "Observation time date converted to gestational age from estimated date of delivery at Validation Hospital"
  ) +
  theme_minimal() +
  theme(legend.position = "none")

save_figure(gaval_patternplot_colour, "PSM_Validation_BoxPlot_GA", fig_dir, width = 10, height = 4)

## Box plot BW
ga_valpatternplot_bw <- ggplot(ga_observation_data_val, aes(x = pattern, y = ga)) +
  scale_y_continuous(breaks = seq(0, 300, 50)) +
  geom_boxplot() +
  labs(
    y = "Gestation age of observation (days)",
    x = "Pattern",
    caption = "Observation time date converted to gestational age from estimated date of delivery at Validation Hospital"
  ) +
  theme_minimal()

save_figure(ga_valpatternplot_bw, "PSM_Validation_BoxPlotBW_GA", fig_dir, width = 10, height = 4)


###############################################################################
## PATTERN 1 - All Observed
###############################################################################
# Set validation Matrix (same formula as psm_model_1)
psm1_val_model <- lrm(Outcome ~
                        ga +
                        rcs(imd_score, 3) +
                        Temp + Pulse +
                        rcs(DiastolicBP, 3) +
                        rcs(SystolicBP, 3) +
                        rcs(Resps, 3) +
                        rcs(O2Saturations, 3) +
                        rcs(maternalage, 3) +
                        BMI +
                        previous_earlypregnancyloss,
                      data = psm1_val_data, x = TRUE, y = TRUE)

## Make predictions with current linear predictor
X_psm1_val <- model.matrix(psm1_val_model)
LP_psm1_val <- c(X_psm1_val %*% psm1.final.lp)
PR_psm1_val <- expit_fnc(LP_psm1_val)

## Predictions dataset
psm1_val_preds1 <- data.frame(
  Y = psm1_val_data$Outcome,
  Predicted_Risks = PR_psm1_val
)

## Performance before recalibration
psm1_val_target_measures <- predictive.performance.function(predictions = psm1_val_preds1)
set.seed(45672)
psm1_val_target_measures <- add_r2(psm1_val_target_measures, psm1_val_preds1, R = B_r2)

## Calibration
calibration_plots(PR_psm1_val, psm1_val_data$Outcome, "PSM1_Validation_Calibration", fig_dir)


###############################################################################
## PATTERN 2 - Pulse observed
###############################################################################
# Set validation Matrix (same formula as psm_model_2)
psm2_val_model <- lrm(Outcome ~
                        maternalage +
                        imd_score +
                        BMI +
                        ga * rcs(Pulse, 3) +
                        Smoker +
                        previous_cs,
                      data = psm2_val_data, x = TRUE, y = TRUE)

## Make predictions with current linear predictor
psm2_val_matrix <- model.matrix(psm2_val_model)
LP_psm2_val <- c(psm2_val_matrix %*% psm2.final.lp)
PR_psm2_val <- expit_fnc(LP_psm2_val)

## Predictions dataset
psm2_val_preds1 <- data.frame(
  Y = psm2_val_data$Outcome,
  Predicted_Risks = PR_psm2_val
)
## Performance before recalibration
psm2_val_target_measures <- predictive.performance.function(predictions = psm2_val_preds1)
set.seed(45672)
psm2_val_target_measures <- add_r2(psm2_val_target_measures, psm2_val_preds1, R = B_r2)

## Calibration
calibration_plots(PR_psm2_val, psm2_val_data$Outcome, "PSM2_Validation_Calibration", fig_dir)


###############################################################################
## PATTERN 3 - Pulse and Blood Pressure observed
###############################################################################
# Set validation Matrix (same formula as psm_model_3)
psm3_val_model <- lrm(Outcome ~
                        rcs(ga, 3) +
                        rcs(imd_score, 3) +
                        maternalage +
                        BMI +
                        Pulse +
                        DiastolicBP +
                        rcs(SystolicBP, 3) +
                        previous_cs,
                      data = psm3_val_data,
                      x = TRUE, y = TRUE)

## Make predictions with current linear predictor
X_psm3_val <- model.matrix(psm3_val_model)
LP_psm3_val <- c(X_psm3_val %*% psm3.final.lp)
PR_psm3_val <- expit_fnc(LP_psm3_val)

## Predictions dataset
psm3_val_preds1 <- data.frame(
  Y = psm3_val_data$Outcome,
  Predicted_Risks = PR_psm3_val
)

## Performance before recalibration
psm3_val_target_measures <- predictive.performance.function(predictions = psm3_val_preds1)
set.seed(45672)
psm3_val_target_measures <- add_r2(psm3_val_target_measures, psm3_val_preds1, R = B_r2)

## Calibration
calibration_plots(PR_psm3_val, psm3_val_data$Outcome, "PSM3_Validation_Calibration", fig_dir)


###############################################################################
## PATTERN 4 - Blood Pressure observed
###############################################################################
# Set validation Matrix (same formula as psm_model_4)
psm4_val_model <- lrm(Outcome ~
                        ga +
                        maternalage +
                        BMI +
                        rcs(DiastolicBP, 3) +
                        rcs(SystolicBP, 3) +
                        rcs(imd_score, 3) +
                        Previous_Preg_SMM,
                      data = psm4_val_data,
                      x = TRUE, y = TRUE)

## Make predictions with current linear predictor
psm4_val_matrix <- model.matrix(psm4_val_model)
LP_psm4_val <- c(psm4_val_matrix %*% psm4.final.lp)
PR_psm4_val <- expit_fnc(LP_psm4_val)

## Predictions dataset
psm4_val_preds1 <- data.frame(
  Y = psm4_val_data$Outcome,
  Predicted_Risks = PR_psm4_val
)

## Performance before recalibration
psm4_val_target_measures <- predictive.performance.function(predictions = psm4_val_preds1)
set.seed(45672)
psm4_val_target_measures <- add_r2(psm4_val_target_measures, psm4_val_preds1, R = B_r2)

## Calibration
calibration_plots(PR_psm4_val, psm4_val_data$Outcome, "PSM4_Validation_Calibration", fig_dir)

## Re-Calibrate Model
#------------------------------------------------------------
## FLAG: datadist(psm4_val_data) removed: it fails on all-missing Pulse and is not needed here
psm4_fit_val <- lrm(Outcome ~ LP_psm4_val, data = psm4_val_data)
psm4_fit_val
psm4_val_slope <- unname(coef(psm4_fit_val)[2])
psm4_val_slope
##  Use shrunk coefficients no intercept
psm4_val_shrunkcoefficients <- psm4.final.lp[-1] * psm4_val_slope
# apply to matrix without intercept
psm4.val.lp.new <- as.numeric(psm4_val_matrix[, -c(1)] %*% psm4_val_shrunkcoefficients)

## Now re-calculate the intercept
psm4.val.intercept.new <- glm(psm4_val_data$Outcome ~ offset(psm4.val.lp.new), family = binomial)
psm4.val.intercept.new$coefficients[1]

## Final
psm4.val.final.lp <- psm4.final.lp * psm4_val_slope
psm4.val.final.lp[1] <- unname(coef(psm4.val.intercept.new)[1])
psm4.val.final.lp

## Predictions updated
LP_psm4_valupdated <- as.numeric(psm4_val_matrix %*% psm4.val.final.lp)
PR_psm4_valupdated <- expit_fnc(LP_psm4_valupdated)

# Predictions dataset
psm4_val_preds2 <- data.frame(
  Y = psm4_val_data$Outcome,
  Predicted_Risks = PR_psm4_valupdated)

## Updated model performance
psm4_val_target_measures2 <- predictive.performance.function(predictions = psm4_val_preds2)

## Calibration after recalibration
calibration_plots(PR_psm4_valupdated, psm4_val_data$Outcome, "PSM4_Validation_Updated_Calibration", fig_dir)


###############################################################################
## PATTERN 5 - All Remaining
###############################################################################
dd <- datadist(psm5_val_data)
options(datadist = 'dd')

# Set validation Matrix (same formula as psm_model_5)
psm5_val_model <- lrm(Outcome ~
                        maternalage +
                        imd_score +
                        Temp_CompletewithImputation +
                        Pulse_CompletewithImputation +
                        DiastolicBP_CompletewithImputation +
                        SystolicBP_CompletewithImputation +
                        Resps_CompletewithImputation +
                        O2Saturations_CompletewithImputation,
                      data = psm5_val_data,
                      x = TRUE, y = TRUE)

## Make predictions with current linear predictor
psm5_val_matrix <- model.matrix(psm5_val_model)
LP_psm5_val <- c(psm5_val_matrix %*% psm5.final.lp)
PR_psm5_val <- expit_fnc(LP_psm5_val)

## Predictions dataset
psm5_val_preds1 <- data.frame(
  Y = psm5_val_data$Outcome,
  Predicted_Risks = PR_psm5_val
)

## Performance before recalibration
psm5_val_target_measures <- predictive.performance.function(predictions = psm5_val_preds1)
set.seed(45672)
psm5_val_target_measures <- add_r2(psm5_val_target_measures, psm5_val_preds1, R = B_r2)

## Calibration
calibration_plots(PR_psm5_val, psm5_val_data$Outcome, "PSM5_Validation_Calibration", fig_dir)

## Re-Calibrate Model
#------------------------------------------------------------
psm5_fit_val <- lrm(Outcome ~ LP_psm5_val, data = psm5_val_data)
psm5_fit_val
psm5_val_slope <- unname(coef(psm5_fit_val)[2])
psm5_val_slope
##  Use shrunk coefficients (this time including the intercept)
psm5_val_shrunkcoefficients <- psm5.final.lp * psm5_val_slope
psm5.val.lp.new <- psm5_val_matrix %*% psm5_val_shrunkcoefficients

## Now re-calculate the intercept
psm5.val.intercept.new <- glm(psm5_val_data$Outcome ~ offset(psm5.val.lp.new), family = binomial)
psm5.val.intercept.new$coefficients[1]

## Update LP
## Note: the shrunk intercept and the new intercept are added together here,
## because the shrunk intercept was included in the offset.
psm5.val.final.lp <- psm5.final.lp * psm5_val_slope
psm5.val.final.lp[1] <- psm5_val_shrunkcoefficients[1] + unname(coef(psm5.val.intercept.new)[1])

## Predictions updated
LP_psm5_valupdated <- c((psm5_val_model$x %*% psm5.val.final.lp[-1]) + psm5.val.final.lp[1])
PR_psm5_valupdated <- expit_fnc(LP_psm5_valupdated)

# Predictions dataset
psm5_val_preds2 <- data.frame(
  Y = psm5_val_data$Outcome,
  Predicted_Risks = PR_psm5_valupdated)

## Updated model performance
psm5_val_target_measures2 <- predictive.performance.function(predictions = psm5_val_preds2)

## Calibration after recalibration
calibration_plots(PR_psm5_valupdated, psm5_val_data$Outcome, "PSM5_Validation_Updated_Calibration", fig_dir)


####################################################################
## PSM Model Validation - all patterns together
####################################################################
## Overall original predictions
psm_val_preds1 <- rbind(psm1_val_preds1, psm2_val_preds1, psm3_val_preds1,
                        psm4_val_preds1, psm5_val_preds1)

psm_val_target_measures1 <- predictive.performance.function(predictions = psm_val_preds1)
set.seed(45672)
psm_val_target_measures1 <- add_r2(psm_val_target_measures1, psm_val_preds1, R = B_r2)

## Calibration
calibration_plots(psm_val_preds1$Predicted_Risks, psm_val_preds1$Y, "PSM_Validation_Calibration", fig_dir)


################################################################################
## SAVE TABLES
################################################################################
## Pattern descriptions
write.csv(pattern_summary, file.path(tables_dir, "PSM_PatternSummary_Development.csv"), row.names = FALSE)
write.csv(pattern_summary_val, file.path(tables_dir, "PSM_PatternSummary_Validation.csv"), row.names = FALSE)
write.csv(ga_observation_summary, file.path(tables_dir, "PSM_GAandNumberofWomen_Development.csv"), row.names = FALSE)
write.csv(ga_observation_summary_val, file.path(tables_dir, "PSM_GAandNumberofWomen_Validation.csv"), row.names = FALSE)

## Performance
write.csv(psm_apparent, file.path(tables_dir, "PSM_ApparentPerformance.csv"), row.names = FALSE)
write.csv(psm_optimism_measures, file.path(tables_dir, "PSM_InternalValidation.csv"), row.names = FALSE)

psm_val_performance <- rbind(
  psm1_val_target_measures %>% mutate(Model = "Pattern 1", Recalibrated = "No"),
  psm2_val_target_measures %>% mutate(Model = "Pattern 2", Recalibrated = "No"),
  psm3_val_target_measures %>% mutate(Model = "Pattern 3", Recalibrated = "No"),
  psm4_val_target_measures %>% mutate(Model = "Pattern 4", Recalibrated = "No"),
  psm5_val_target_measures %>% mutate(Model = "Pattern 5", Recalibrated = "No"),
  psm_val_target_measures1 %>% mutate(Model = "Pattern Sub Model(Overall)", Recalibrated = "No")
)
psm_val_performance_updated <- rbind(
  psm4_val_target_measures2 %>% mutate(Model = "Pattern 4", Recalibrated = "Yes"),
  psm5_val_target_measures2 %>% mutate(Model = "Pattern 5", Recalibrated = "Yes")
)
write.csv(psm_val_performance, file.path(tables_dir, "PSM_ExternalValidation.csv"), row.names = FALSE)
write.csv(psm_val_performance_updated, file.path(tables_dir, "PSM_ExternalValidationUpdated.csv"), row.names = FALSE)

## Coefficients
psm_coefficients <- rbind(
  data.frame(Model = "Pattern 1", term = names(psm1.final.lp), dev_coefficient = unname(psm1.final.lp), val_updated_coefficient = NA),
  data.frame(Model = "Pattern 2", term = names(psm2.final.lp), dev_coefficient = unname(psm2.final.lp), val_updated_coefficient = NA),
  data.frame(Model = "Pattern 3", term = names(psm3.final.lp), dev_coefficient = unname(psm3.final.lp), val_updated_coefficient = NA),
  data.frame(Model = "Pattern 4", term = names(psm4.final.lp), dev_coefficient = unname(psm4.final.lp), val_updated_coefficient = unname(psm4.val.final.lp)),
  data.frame(Model = "Pattern 5", term = names(psm5.final.lp), dev_coefficient = unname(psm5.final.lp), val_updated_coefficient = unname(psm5.val.final.lp))
)
write.csv(psm_coefficients, file.path(tables_dir, "PSM_Coefficients.csv"), row.names = FALSE)

## Predictions (patient level)
write.csv(psm_1, file.path(tables_dir, "PSM_Predictions_Development_P1.csv"), row.names = FALSE)
write.csv(psm_2, file.path(tables_dir, "PSM_Predictions_Development_P2.csv"), row.names = FALSE)
write.csv(psm_3, file.path(tables_dir, "PSM_Predictions_Development_P3.csv"), row.names = FALSE)
write.csv(psm_4, file.path(tables_dir, "PSM_Predictions_Development_P4.csv"), row.names = FALSE)
write.csv(psm_5, file.path(tables_dir, "PSM_Predictions_Development_P5.csv"), row.names = FALSE)
write.csv(psm_preds, file.path(tables_dir, "PSM_Predictions_Development_All.csv"), row.names = FALSE)

write.csv(psm1_val_preds1, file.path(tables_dir, "PSM_Predictions_Validation_P1.csv"), row.names = FALSE)
write.csv(psm2_val_preds1, file.path(tables_dir, "PSM_Predictions_Validation_P2.csv"), row.names = FALSE)
write.csv(psm3_val_preds1, file.path(tables_dir, "PSM_Predictions_Validation_P3.csv"), row.names = FALSE)
write.csv(psm4_val_preds1, file.path(tables_dir, "PSM_Predictions_Validation_P4.csv"), row.names = FALSE)
write.csv(psm5_val_preds1, file.path(tables_dir, "PSM_Predictions_Validation_P5.csv"), row.names = FALSE)
write.csv(psm_val_preds1, file.path(tables_dir, "PSM_Predictions_Validation_All.csv"), row.names = FALSE)

write.csv(psm4_val_preds2, file.path(tables_dir, "PSM_Predictions_ValidationUpdated_P4.csv"), row.names = FALSE)
write.csv(psm5_val_preds2, file.path(tables_dir, "PSM_Predictions_ValidationUpdated_P5.csv"), row.names = FALSE)
