####################################################################
# Packages
####################################################################
library(tidymodels)
library(doParallel)
library(tidyverse)
library(lubridate)
library(stringr)
library(rms)
library(xgboost)
library(pROC)
library(tictoc)
###################################################################
## Directory
####################################################################
fig_dir <- "output/figures/xgboost"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)


###############################################################################
## MODEL BUILDING 
###############################################################################
## NOTE: This is following hyper parametisation.. 
## Set seed
################
set.seed(42)

## Set-up train data
####################
train_data <-  development_dataset %>%
  select(ga , Temp , Pulse , SystolicBP , DiastolicBP ,
         Resps , O2Saturations , maternalage,BMI,imd_score,
         Gravidity_total,previous_cs ,
         previous_earlypregnancyloss,Previous_Preg_SMM) 
#Druguse,Smoker,pre_existing_med

binary_vars <- c(
                 "previous_cs",
                 "previous_earlypregnancyloss",
                 "Previous_Preg_SMM") 
## Removing Druguse Smoker pre_existing_med to help improve overfititng


train_data[binary_vars] <- lapply(train_data[binary_vars], function(x) {
  as.integer(x %in% c("Yes", "Y", "1", 1, TRUE))
})


## Set-Up Outcome 
#######################
development_dataset <- development_dataset %>% mutate(Y=factor(Outcome, levels = c(0,1)))

Y_train <-  as.integer(development_dataset$Y)-1
table(Y_train)

## Set-up DMatrix
####################################################################
train = xgb.DMatrix(data=as.matrix(train_data),
                    label=Y_train)


# 1. Setup Data and Parameters (From your image)
set.seed(42)
xgb_params <- list(
  booster = "gbtree",
  eta = 0.3,
  max_depth = 3,
  gamma = 4,
  subsample = 0.8,
  colsample_bytree = 1,
  objective = "binary:logistic",
  eval_metric = "auc"
)

# 2. Cross-Validation to find Optimal Rounds and Estimate Optimism
# Enable 'prediction = TRUE' to get the out-of-fold predictions for R2/Calibration
cv_results <- xgb.cv(
  params = xgb_params,
  data = train,
  nrounds = 50,
  nfold = 10,
  stratified = F,
  early_stopping_rounds = 10,
  maximize = TRUE,
  prediction = TRUE, # Needed for OOF R2 and Calibration
  verbose = 0
)

best_n <- cv_results$early_stop$best_iteration

# 3. Train Final "Apparent" Model
final_model <- xgb.train(
  params = xgb_params,
  data = train,
  nrounds = best_n,
  verbose = 0
)

#  Apparent Performance 
## NOte I calculate twice, once with the function and once manually to get optimism from IV
apparent_preds <- predict(final_model, train)
apparent_data <- as.data.frame(cbind( development_dataset$Outcome, apparent_preds))
# apparent_performance <- predictive.performance.function(predictions=apparent_data)
# apparent_performance <- apparent_performance %>% mutate(Model="XGBoost")
# 
# view(apparent_performance)
###############################################################################
# Internal calibration 
##-###########################################################################
# Extract Metrics 
y_true <- getinfo(train, "label")
apparent_preds <- predict(final_model, train)
cv_preds <- cv_results$cv_predict$pred 
apparent_lp <- qlogis(apparent_preds)
cv_lp       <- qlogis(cv_preds)

# --- R-Squared (Nagelkerke/Pseudo R2 equivalent) ---
r2_apparent <- 1 - (sum((y_true - apparent_preds)^2) / sum((y_true - mean(y_true))^2))
r2_cv       <- 1 - (sum((y_true - cv_preds)^2) / sum((y_true - mean(y_true))^2))

# --- Cox-Snell R-Squared (Apparent & CV) ---
## Constants
      n <- length(y_true)
      p_null <- mean(y_true)
      lp_null <- log(p_null / (1 - p_null))

# Null Log-Likelihood (Intercept-only model)
      ll_null <- sum(y_true * lp_null - log(1 + exp(lp_null)))

# Cos snell apparent 
ll_apparent    <- sum(y_true * apparent_lp - log(1 + exp(apparent_lp)))
r2_cs_apparent <- 1 - exp((2 / n) * (ll_null - ll_apparent))

# Cos snell CV
ll_cv    <- sum(y_true * cv_lp - log(1 + exp(cv_lp)))
r2_cs_cv <- 1 - exp((2 / n) * (ll_null - ll_cv))

# --- Calibration Intercept (Calibration-in-the-large) ---
# dat_app/dat_cv prevent the "variable lengths differ" error
dat_app <- data.frame(y = y_true, lp = qlogis(pmax(pmin(apparent_preds, 0.999), 0.001)))
int_apparent <- coef(glm(y ~ offset(lp), data = dat_app, family = binomial))[1]

dat_cv <- data.frame(y = y_true, lp = qlogis(pmax(pmin(cv_preds, 0.999), 0.001)))
int_cv <- coef(glm(y ~ offset(lp), data = dat_cv, family = binomial))[1]

# --- Calibration Slope ---
slope_apparent <- coef(glm(y ~ lp, data = dat_app, family = binomial))[2]
slope_cv       <- coef(glm(y ~ lp, data = dat_cv, family = binomial))[2]

# --- AUC (Discrimination) ---
apparent_auc <- as.numeric(auc(y_true, apparent_preds, direction = "<", levels = c(0, 1)))
cv_auc       <- max(cv_results$evaluation_log$test_auc_mean)

# --- Brier Score ---
brier_apparent <- mean((y_true - apparent_preds)^2)
brier_cv       <- mean((y_true - cv_preds)^2)

# --- Mean Bias (Predicted - Actual) ---
bias_apparent <- mean(apparent_preds - y_true)
bias_cv       <- mean(cv_preds - y_true)

# 5. Final TRIPOD Table Output (Reordered)
results_table <- data.frame(
  Metric = c("R-Squared", "R2-CoxSnell", "Calibration Intercept", "Calibration Slope", "AUC", "Brier Score", "Mean Bias"),
  Apparent = c(r2_apparent,r2_cs_apparent, int_apparent, slope_apparent, apparent_auc, brier_apparent, bias_apparent),
  Internal_CV = c(r2_cv, r2_cs_cv, int_cv, slope_cv, cv_auc, brier_cv, bias_cv)
)

# Calculate Optimism (Apparent - CV)
results_table$Optimism <- results_table$Apparent - results_table$Internal_CV

# Round for readability
# Round for manuscript-ready display
results_table[, 2:4] <- round(results_table[, 2:4], 5)
print(results_table)

################################################################################
### Validation 
################################################################################
## Set-up test data
######################
test_data <-  validation_dataset %>%
  select(ga , Temp , Pulse , SystolicBP , DiastolicBP ,
         Resps , O2Saturations , maternalage,BMI,imd_score,
         Gravidity_total,previous_cs ,
         previous_earlypregnancyloss,Previous_Preg_SMM) 



binary_vars <- c(
                 "previous_cs",
                 "previous_earlypregnancyloss",
                 "Previous_Preg_SMM")


test_data[binary_vars] <- lapply(test_data[binary_vars], function(x) {
  as.integer(x %in% c("Yes", "Y", "1", 1, TRUE))
})


## Set-Up Outcome 
#######################
validation_dataset <- validation_dataset %>% mutate(Y=factor(Outcome, levels = c(0,1)))

Y_test <-  as.integer(validation_dataset$Y)-1
table(Y_test)

## Set-up DMatrix
####################################################################
test = xgb.DMatrix(data=as.matrix(test_data),
                   label=Y_test)


## Make Predictions 
#####################
validation_dataset$predictions <- predict(final_model, newdata = test, missing = NA)
xgb_val_preds <- validation_dataset %>% select(Outcome, predictions) %>% rename(Y=Outcome)
# ## Create predictions df
# xg_val_target_measures <- predictive.performance.function(predictions=xg_val_preds)
# xg_val_target_measures <- xg_val_target_measures %>% mutate(Model="XGBoost")
# view(xg_val_target_measures)

## Re Calibrate 
#####################
# Use original predictions
predictions <- validation_dataset$predictions

LP <- log(predictions / (1 - predictions))
recal_model <- glm(validation_dataset$Outcome ~ LP, family = binomial)

# Get recalibrated predictions
final_predictions <- predict(recal_model, type = "response")
final_predictions <- as.data.frame(cbind( validation_dataset$Outcome, final_predictions))
colnames(final_predictions) <- c( "Y", "predictions")
# ## Create predictions df
 xg_valupdated_target_measures <- predictive.performance.function(predictions=final_predictions)
 xg_valupdated_target_measures <- xg_valupdated_target_measures %>% mutate(Model="XGBoost")
# view(xg_valupdated_target_measures)




#############################################################################
## PERFORMANCE METRICS OF APPARENT AND EXTERNAL VALIDATION
###############################################################################
colnames(apparent_data) <- c("Y", "Predicted_Risks")
colnames(xgb_val_preds) <- c("Y", "Predicted_Risks")

## R2 and confidence intervals for XGB 
#--------------------------------------------------
## Apparent Performance 
xgb_target_measures <- predictive.performance.function(predictions=apparent_data)
set.seed(1278)
xgb_r2_results <- boot(data = apparent_data, statistic = calc_r2, R = 1000)
## Extract point and 95% CIs
xgb_rcs <- xgb_r2_results$t0[1]
xgb_ci_rcs <- boot.ci(xgb_r2_results, type = "perc", index = 1) # Cox-Snell
xgb_rn <- xgb_r2_results$t0[2]

xgb_ci_rn  <- boot.ci(xgb_r2_results, type = "perc", index = 2) # Nagelkerke
## Coefficient of each R2
# For Cox-Snell (index 1)
xgb_target_measures$R2CS <- xgb_rcs
xgb_target_measures$R2CS_lower <- xgb_ci_rcs$percent[4]
xgb_target_measures$R2CS_upper <- xgb_ci_rcs$percent[5]

# For Nagelkerke (index 2)
xgb_target_measures$R2N <- xgb_rn
xgb_target_measures$R2N_lower <- xgb_ci_rn$percent[4]
xgb_target_measures$R2N_upper <- xgb_ci_rn$percent[5]


## External validation
xgb_val_target_measures <- predictive.performance.function(predictions=xgb_val_preds)
set.seed(1678)
xgb_val_r2_results <- boot(data = xgb_val_preds, statistic = calc_r2, R = 1000)
## Extract point and 95% CIs
xgb_val_rcs <- xgb_val_r2_results$t0[1]
xgb_val_ci_rcs <- boot.ci(xgb_val_r2_results, type = "perc", index = 1) # Cox-Snell
xgb_val_rn <- xgb_val_r2_results$t0[2]
xgb_val_ci_rn  <- boot.ci(xgb_val_r2_results, type = "perc", index = 2) # Nagelkerke
## Coefficient of each R2
# For Cox-Snell (index 1)
xgb_val_target_measures$R2CS <- xgb_val_rcs
xgb_val_target_measures$R2CS_lower <- xgb_val_ci_rcs$percent[4]
xgb_val_target_measures$R2CS_upper <- xgb_val_ci_rcs$percent[5]

# For Nagelkerke (index 2)
xgb_val_target_measures$R2N <- xgb_val_rn
xgb_val_target_measures$R2N_lower <- xgb_val_ci_rn$percent[4]
xgb_val_target_measures$R2N_upper <- xgb_val_ci_rn$percent[5]


## Updated CI and Estimate
xgb_apparentev <- list(
  xgb_target_measures = xgb_target_measures, 
  xgb_val_target_measures = xgb_val_target_measures
  
  
)


#############################################################################
## OVERALL CALIBRATION PLOTS 
###############################################################################
##################################################################################
# ## CALIBRATION plots
################################################################################
calibration_plots(apparent_preds, development_dataset$Outcome, "XGB_Development_Calibration", fig_dir)
calibration_plots(predictions, validation_dataset$Outcome, "XGB_Validation_Calibration", fig_dir)
################################################################################
## Create Results File
################################################################################
importance_matrix <- xgb.importance(feature_names = colnames(train), model = final_model)

write.csv(importance_matrix, file.path(tables_dir, "XGB_FeatureImportance.csv"), row.names = FALSE)
write.csv(data.frame(parameter = c(names(xgb_params), "nrounds"),
                     value = c(unlist(xgb_params), best_n)),
          file.path(tables_dir, "XGB_Hyperparameters.csv"), row.names = FALSE)
write.csv(xgb_target_measures, file.path(tables_dir, "XGB_ApparentPerformance.csv"), row.names = FALSE)
write.csv(results_table, file.path(tables_dir, "XGB_InternalValidation.csv"), row.names = FALSE)
write.csv(xgb_val_target_measures, file.path(tables_dir, "XGB_ExternalValidation.csv"), row.names = FALSE)
write.csv(xg_valupdated_target_measures, file.path(tables_dir, "XGB_ExternalValidationUpdated.csv"), row.names = FALSE)
write.csv(apparent_data, file.path(tables_dir, "XGB_Predictions_Development.csv"), row.names = FALSE)
write.csv(data.frame(Y = y_true, Predicted_Risks = cv_preds), file.path(tables_dir, "XGB_Predictions_InternalCV.csv"), row.names = FALSE)
write.csv(xgb_val_preds, file.path(tables_dir, "XGB_Predictions_Validation.csv"), row.names = FALSE)
write.csv(final_predictions, file.path(tables_dir, "XGB_Predictions_ValidationUpdated.csv"), row.names = FALSE)