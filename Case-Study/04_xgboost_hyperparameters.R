################################################################################
# 00_IdentifyBestParameters
################################################################################
################################################################################

####################################################################
#Load relevant libraries 
####################################################################
library(tidymodels)
library(doParallel)
library(tidyverse)
library(lubridate)
library(stringr)
library(rms)
library(dplyr)
library(broom)
library(pROC)
library(xgboost)

####################################################################
# Functions for running iterations
####################################################################


####---------------------------------------
##  Create XG Model for each parameter variation  
####---------------------------------------
xg_function  <- function(data) {
  
  
  
  xgb_params <- list(
    booster="gbtree", 
    eta=eta, 
    max_depth=max_depth, 
    gamma = gamma, 
    subsample = subsample, 
    colsample_bytree=colsample_bytree, 
    objective="binary:logistic", 
    eval_metric="auc"
  )
  
  
  xg_model <- xgb.train(
    params=xgb_params,
    data=data, 
    nrounds=nrounds, 
    verbose =1)
  
  return(xg_model)
  
}


####---------------------------------------
##   Make Predictions 
####---------------------------------------
prediction_function <- function(data, xg_model) {
  
predictions <- predict(xg_model, train)
output_predictions <- data.frame("Y" = development_dataset$Outcome) #defining the Y as the Y column from the imputed datasets
final_predictions <- cbind(output_predictions, predictions)
}





########################################################################
### CALL FUNCTIONS 
#######################################################################
####---------------------------------------
## Parameter options 
####---------------------------------------

sims_parameters <- crossing(
  eta = c(0.01, 0.05, 0.1,0.2,0.3),
  max_depth = c(3,4,5,6), 
  gamma = c(4), 
  subsample = c(0.75, 0.8, 0.9, 1.0),
  colsample_bytree = c(1), 
  nrounds = c(50, 100, 500, 1000)
)



all_results <- vector("list", nrow(sims_parameters))

set.seed(56)
for (i in 1:nrow(sims_parameters)) {
  # Extract parameters for the current iteration
  eta <- sims_parameters$eta[i]
  max_depth <- sims_parameters$max_depth[i]
  gamma <- sims_parameters$gamma[i]
  subsample <- sims_parameters$subsample[i]
  colsample_bytree <-sims_parameters$colsample_bytree[i]
  nrounds <- sims_parameters$nrounds[i]
  


xg_model <- xg_function(data = train)
predictions <- prediction_function(data = train,
                                   xg_model = xg_model)
target_measures <- predictive.performance.function(predictions=predictions)

# ---- bind parameters + measures ----
parameters_df <- sims_parameters[i, , drop = FALSE]
parameters_df <- parameters_df[rep(1, nrow(target_measures)), ]

results_df <- bind_cols(parameters_df, target_measures)

# OPTIONAL: add iteration id
results_df$iteration <- i

# STORE results
all_results[[i]] <- results_df
}


## Join all 
all_results_fixed <- lapply(all_results, function(df) {
  df$AUC <- as.numeric(df$AUC)
  df
})

final_results_df <- dplyr::bind_rows(all_results_fixed)


write.csv(final_results_df, file.path(tables_dir, "XGB_HyperparameterSearch.csv"), row.names = FALSE)