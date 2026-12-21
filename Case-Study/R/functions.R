################################################################################
### Shared functions
################################################################################
## Used by 01_reference_ranges.R, 02_regression_imputation.R and
## 03_pattern_submodels.R. Functions only replace code that was repeated;
## model fitting stays written out in each script.


################################################################################
## Inverse logit
################################################################################
expit_fnc <- function(x) 1 / (1 + exp(-x))


################################################################################
## Predictive performance: Brier, AUC, calibration intercept and slope, bias
################################################################################
## Unchanged from the original FUNCTION_PredictivePerformance.R.
## 'predictions' is a data frame: first column Y, then one column per model.
predictive.performance.function <- function(predictions) {
  # Extract Y (true labels)
  Y <- predictions$Y

  # Initialize an empty list to store results for each model
  results_list <- list()

  # Loop through each prediction column (excluding Y)
  for (col_name in colnames(predictions)[-1]) {
    Predicted_Risks <- predictions[[col_name]]  # Extract predictions for current model

    ## Calculate Brier Score
    Brier_individuals <- (Predicted_Risks - Y)^2
    Brier <- mean(Brier_individuals)
    Brier_var <- var(Brier_individuals) / length(Predicted_Risks)
    Brier_CI <- paste0(round(Brier, 5), " (",
                       round(Brier - 1.96 * sqrt(Brier_var), 5), ", ",
                       round(Brier + 1.96 * sqrt(Brier_var), 5), ")")

    # Calculate baseline Brier Score
    p_baseline <- mean(Y)
    Brier_baseline <- mean((p_baseline - Y)^2)

    # Scale the Brier Score
    Brier_scaled <- ifelse(mean(Y) %in% c(0, 1), NA, 1 - (Brier / Brier_baseline))

    ## Calibration Measures
    LP <- log(Predicted_Risks / (1 - Predicted_Risks))  # Log odds of predictions

    Cal_Int_model <- glm(Y ~ offset(LP), family = binomial(link = "logit"))
    Cal_Int_var <- vcov(Cal_Int_model)[1, 1]
    Cal_Int <- coef(Cal_Int_model)[1]
    Cal_Int_CI <- paste0(round(Cal_Int, 5), " (",
                         round(Cal_Int - 1.96 * sqrt(Cal_Int_var), 5), ", ",
                         round(Cal_Int + 1.96 * sqrt(Cal_Int_var), 5), ")")

    Cal_Slope_model <- glm(Y ~ LP, family = binomial(link = "logit"))
    Cal_Slope_var <- vcov(Cal_Slope_model)[2, 2]
    Cal_Slope <- coef(Cal_Slope_model)[2]
    Cal_Slope_CI <- paste0(round(Cal_Slope, 3), " (",
                           round(Cal_Slope - 1.96 * sqrt(Cal_Slope_var), 3), ", ",
                           round(Cal_Slope + 1.96 * sqrt(Cal_Slope_var), 3), ")")

    ## AUC Calculation
    roc_obj <- roc(response = Y, predictor = as.vector(Predicted_Risks), direction = "<", levels = c(0, 1))
    AUC <- roc_obj$auc
    AUC_var <- var(roc_obj, method = "delong")
    AUC_CI <- paste0(round(AUC, 3), " (",
                     round(AUC - 1.96 * sqrt(AUC_var), 3), ", ",
                     round(AUC + 1.96 * sqrt(AUC_var), 3), ")")
    ## Bias
    bias <- mean(Y - Predicted_Risks)

    ## Store results in a data frame
    results_list[[col_name]] <- data.frame(
      "Cal_Int" = Cal_Int,
      "Cal_Int_var" = Cal_Int_var,
      "Cal_Int_CI" = Cal_Int_CI,

      "Cal_Slope" = Cal_Slope,
      "Cal_Slope_var" = Cal_Slope_var,
      "Cal_Slope_CI" = Cal_Slope_CI,

      "AUC" = as.numeric(AUC),
      "AUC_var" = AUC_var,
      "AUC_CI" = AUC_CI,

      "Brier" = Brier,
      "Brier_var" = Brier_var,
      "Brier_scaled" = Brier_scaled,
      "Brier_CI" = Brier_CI,

      "Bias" = bias
    )
  }

  # Combine results into a single data frame
  Target_measures <- do.call(rbind, results_list)

  return(Target_measures)
}


################################################################################
## Cox-Snell and Nagelkerke R2 (statistic for boot())
################################################################################
## Unchanged from the original FUNCTION_R2withConfidenceIntervals.R.
## 'data' has columns Y and Predicted_Risks.
calc_r2 <- function(data, indices) {
  # Resample the data (for the bootstrap)
  d <- data[indices, ]

  Y <- d$Y
  Predicted_Risks <- d$Predicted_Risks
  LP <- log(Predicted_Risks / (1 - Predicted_Risks))  # Log odds of predictions

  # --- LOG-LIKELIHOOD FULL (Fixed LP = 1) ---
  fit_full <- glm(Y ~ 0 + offset(LP), data = d, family = binomial)
  ll_full <- as.numeric(logLik(fit_full))

  # --- LOG-LIKELIHOOD NULL (Intercept only) ---
  fit_null <- glm(Y ~ 1, data = d, family = binomial)
  ll_null <- as.numeric(logLik(fit_null))

  # --- CALCULATIONS ---
  n <- nrow(d)
  LR <- -2 * (ll_null - ll_full)

  # Cox-Snell R2
  r2cs <- 1 - exp(-LR / n)

  # Nagelkerke R2 (Max-rescaled)
  max_r2cs <- 1 - exp((2 * ll_null) / n)
  r2N <- r2cs / max_r2cs

  return(c(r2cs, r2N))
}


################################################################################
## Add R2 with bootstrap percentile 95% CIs to a target measures table
################################################################################
## Replaces the block (boot, boot.ci, R2CS/R2N columns) that was repeated
## for every model. Set the seed before calling.
add_r2 <- function(target_measures, predictions, R = 1000) {
  r2_results <- boot(data = predictions, statistic = calc_r2, R = R)
  ci_rcs <- boot.ci(r2_results, type = "perc", index = 1) # Cox-Snell
  ci_rn  <- boot.ci(r2_results, type = "perc", index = 2) # Nagelkerke

  # For Cox-Snell (index 1)
  target_measures$R2CS <- r2_results$t0[1]
  target_measures$R2CS_lower <- ci_rcs$percent[4]
  target_measures$R2CS_upper <- ci_rcs$percent[5]

  # For Nagelkerke (index 2)
  target_measures$R2N <- r2_results$t0[2]
  target_measures$R2N_lower <- ci_rn$percent[4]
  target_measures$R2N_upper <- ci_rn$percent[5]

  target_measures
}


################################################################################
## Optimism table from rms::validate()
################################################################################
## Replaces the values that were typed in by hand. AUC = (1 + Dxy) / 2.
## Optimism for AUC is training AUC - test AUC (on the AUC scale), so that
## corrected = original - optimism holds on every row.
optimism_table <- function(validate_output) {
  rows <- c("Dxy", "R2", "Intercept", "Slope", "B")
  optimism_measures <- data.frame(
    metric    = c("AUC", "R2", "Intercept", "Slope", "Brier"),
    original  = validate_output[rows, "index.orig"],
    training  = validate_output[rows, "training"],
    test      = validate_output[rows, "test"],
    optimism  = validate_output[rows, "optimism"],
    corrected = validate_output[rows, "index.corrected"]
  )
  optimism_measures[1, c("original", "training", "test", "corrected")] <-
    (1 + optimism_measures[1, c("original", "training", "test", "corrected")]) / 2
  optimism_measures$optimism[1] <- optimism_measures$training[1] - optimism_measures$test[1]
  rownames(optimism_measures) <- NULL
  optimism_measures
}


################################################################################
## Save a figure as PDF and SVG
################################################################################
save_figure <- function(plot, name, fig_dir, width, height) {
  ggsave(filename = file.path(fig_dir, paste0(name, ".pdf")), plot = plot,
         device = cairo_pdf, width = width, height = height, units = "in")
  ggsave(filename = file.path(fig_dir, paste0(name, ".svg")), plot = plot,
         device = "svg", width = width, height = height, units = "in")
}


################################################################################
## Decile calibration plot at three scales
################################################################################
## Replaces the calibration plot block that was repeated for every model.
## Saves <name>_Unscaled, <name>_Scaledto01 and <name>_Scaledto005
## (PDF and SVG, 6 x 4 in). 'pred' and 'obs' must be in the same row order.
calibration_plots <- function(pred, obs, name, fig_dir) {
  pred <- as.numeric(pred)
  # Group predicted probabilities
  group.dec <- cut(pred, quantile(pred, c(seq(0, 1, 1 / 10))))
  # Predicted probabilities
  pred.group <- tapply(pred, group.dec, mean)
  # Observed probabilities
  obs.group <- tapply(obs, group.dec, mean)
  mean.cal.plot <- data.frame("Obs" = obs.group, "Pred" = pred.group)

  myX <- scale_x_continuous(limits = c(-0.1, 1.1),
                            breaks = seq(0, 1, 0.1), name = "Predicted Probabilities")
  myY <- scale_y_continuous(limits = c(-0.1, 1.1),
                            breaks = seq(0, 1, 0.1), name = "Observed Probabilities")

  c1 <- ggplot(data = mean.cal.plot, aes(x = Pred, y = Obs)) + geom_point() +
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank()) + myX + myY
  c2 <- c1 + stat_smooth(method = "lm", se = FALSE,
                         formula = y ~ splines::bs(x, 3))
  c3 <- c2 + geom_abline(slope = 1, intercept = 0, linetype = "dashed")

  ## Shrink to scale
  c4 <- c3 + geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    scale_x_continuous(limits = c(-0.01, 0.1),
                       breaks = seq(0, 0.1, 0.01), name = "Predicted Probabilities") +
    scale_y_continuous(limits = c(-0.01, 0.1),
                       breaks = seq(0, 0.1, 0.01), name = "Observed Probabilities")

  ## Shrink to smaller scale
  c5 <- c4 + geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    scale_x_continuous(limits = c(-0.01, 0.05),
                       breaks = seq(0, 0.1, 0.01), name = "Predicted Probabilities") +
    scale_y_continuous(limits = c(-0.01, 0.05),
                       breaks = seq(0, 0.1, 0.01), name = "Observed Probabilities")

  save_figure(c3, paste0(name, "_Unscaled"), fig_dir, width = 6, height = 4)
  save_figure(c4, paste0(name, "_Scaledto01"), fig_dir, width = 6, height = 4)
  save_figure(c5, paste0(name, "_Scaledto005"), fig_dir, width = 6, height = 4)

  invisible(list(unscaled = c3, scaledto01 = c4, scaledto005 = c5))
}


################################################################################
## Observed vital sign vs reference value, by gestational age
################################################################################
## Replaces the 12 copied reference value scatter plots.
reference_value_plot <- function(data, vital, vital_label, y_label, dataset_label) {
  groupmean_col <- paste0(vital, "_groupmean")

  forplot <- data %>%
    select(ga, ga_group, ma_group, all_of(c(vital, groupmean_col))) %>%
    filter(!is.na(.data[[vital]])) %>%
    pivot_longer(
      cols = all_of(c(vital, groupmean_col)),
      names_to = "method",
      values_to = "value"
    ) %>%
    ## Remove duplicates for clearer plot
    distinct()

  ggplot(forplot, aes(x = ga, y = value, color = method)) +
    geom_point(alpha = 0.3, size = 0.8) +
    facet_grid(ma_group ~ .) +
    labs(
      title = paste0(vital_label, " Reference Values Comparison (", dataset_label, " Dataset)"),
      x = "Gestational Age (days)",
      y = y_label,
      color = "Method"
    ) +
    theme_bw() +
    scale_color_brewer(palette = "Set1")
}


################################################################################
## Regression imputation: observed vs predicted vital sign
################################################################################
## Your original plot_imputation(), with the dataset name as an argument.
plot_imputation <- function(df, observed_col, predicted_col, title_name, unit, dataset_label) {
  ggplot(df, aes(x = !!sym(observed_col), y = !!sym(predicted_col))) +
    geom_point(alpha = 0.3, size = 0.8) +
    labs(
      title = paste0(title_name, " Regression Imputation Comparison (", dataset_label, ")"),
      x = paste(title_name, "Observed", unit),
      y = paste(title_name, "Predicted", unit)
    ) +
    theme_bw()
}


################################################################################
## Regression imputation: density of observed vs predicted vital sign
################################################################################
## Unchanged from the original.
plot_density_comparison <- function(df, obs_col, pred_col, title_label, unit) {
  df %>%
    select(Observed = all_of(obs_col), Predictions = all_of(pred_col)) %>%
    pivot_longer(cols = everything(), names_to = "Type", values_to = "Value") %>%
    ggplot(aes(x = Value, fill = Type)) +
    geom_density(alpha = 0.4) +
    scale_fill_manual(values = c("Observed" = "#4682B4", "Predictions" = "#FF7F50")) +
    labs(
      title = paste("Distribution of", title_label),
      subtitle = "Comparing Observed vs. Regression Imputed Values",
      x = paste(title_label, unit),
      y = "Density",
      fill = "Status"
    ) +
    theme_minimal()
}


################################################################################
## Performance of a model for a continuous vital sign
################################################################################
## Same measures as compute_metrics_boot() in the earlier draft, computed on
## rows where both the observed value (y) and prediction (yhat) are present.
## 95% CIs come from variances (normal approximation), not the bootstrap:
##   Calibration-in-the-large, bias : SE of a mean
##   Calibration intercept, slope   : vcov() of lm(y ~ yhat)
##   MSE                            : SE of the mean squared error
##   RMSE                           : delta method, SE(MSE) / (2 * RMSE)
##   Scaled Brier (continuous)      : delta method on 1 - MSE / MSE_null
##   Pearson                        : Fisher z
##   R squared                      : Pearson CI limits squared (R2 = r^2)
##   Spearman                       : Fisher z with Bonett-Wright SE
## Returns one row: the 10 estimates, then _lower, _upper and _CI columns.
compute_metrics <- function(y, yhat) {
  keep <- !is.na(y) & !is.na(yhat)
  y <- y[keep]
  yhat <- yhat[keep]
  n <- length(y)
  z <- qnorm(0.975)

  ## Calibration
  d <- yhat - y
  calibration_in_the_large <- mean(d)
  calibration_in_the_large_se <- sd(d) / sqrt(n)

  cal_model <- lm(y ~ yhat)
  calibration_intercept <- unname(coef(cal_model)[1])
  calibration_intercept_se <- sqrt(vcov(cal_model)[1, 1])
  calibration_slope <- unname(coef(cal_model)[2])
  calibration_slope_se <- sqrt(vcov(cal_model)[2, 2])

  ## Error metrics
  e2 <- (y - yhat)^2
  mse <- mean(e2)
  mse_se <- sd(e2) / sqrt(n)
  rmse <- sqrt(mse)
  rmse_se <- mse_se / (2 * rmse)

  ## Scaled Brier-score analog (continuous), 1 - MSE / MSE_null
  n2 <- (y - mean(y))^2
  mse_null <- mean(n2)
  scaled_brier_continuous <- 1 - (mse / mse_null)
  gradient <- c(-1 / mse_null, mse / mse_null^2)
  scaled_brier_continuous_se <- sqrt(as.numeric(t(gradient) %*% (cov(cbind(e2, n2)) / n) %*% gradient))

  ## Discrimination
  pearson_r <- cor(y, yhat, method = "pearson")
  pearson_ci <- tanh(atanh(pearson_r) + c(-1, 1) * z / sqrt(n - 3))

  r_squared <- summary(cal_model)$r.squared
  r_squared_ci <- sort(pmax(pearson_ci, 0)^2)

  spearman_r <- cor(y, yhat, method = "spearman")
  spearman_ci <- tanh(atanh(spearman_r) + c(-1, 1) * z * sqrt((1 + spearman_r^2 / 2) / (n - 3)))

  ## Bias
  bias <- mean(y - yhat)
  bias_se <- calibration_in_the_large_se

  estimates <- c(
    Calibration_In_The_Large = calibration_in_the_large,
    Calibration_Intercept    = calibration_intercept,
    Calibration_Slope        = calibration_slope,
    MSE                      = mse,
    RMSE                     = rmse,
    Scaled_Brier_Continuous  = scaled_brier_continuous,
    R_Squared                = r_squared,
    Pearson_Correlation      = pearson_r,
    Spearman_Correlation     = spearman_r,
    bias                     = bias
  )

  lower <- c(
    calibration_in_the_large - z * calibration_in_the_large_se,
    calibration_intercept - z * calibration_intercept_se,
    calibration_slope - z * calibration_slope_se,
    mse - z * mse_se,
    rmse - z * rmse_se,
    scaled_brier_continuous - z * scaled_brier_continuous_se,
    r_squared_ci[1],
    pearson_ci[1],
    spearman_ci[1],
    bias - z * bias_se
  )

  upper <- c(
    calibration_in_the_large + z * calibration_in_the_large_se,
    calibration_intercept + z * calibration_intercept_se,
    calibration_slope + z * calibration_slope_se,
    mse + z * mse_se,
    rmse + z * rmse_se,
    scaled_brier_continuous + z * scaled_brier_continuous_se,
    r_squared_ci[2],
    pearson_ci[2],
    spearman_ci[2],
    bias + z * bias_se
  )

  names(lower) <- paste0(names(estimates), "_lower")
  names(upper) <- paste0(names(estimates), "_upper")
  ci_text <- paste0(round(estimates, 5), " (", round(lower, 5), ", ", round(upper, 5), ")")
  names(ci_text) <- paste0(names(estimates), "_CI")

  data.frame(N = n, as.list(estimates), as.list(lower), as.list(upper), as.list(ci_text),
             check.names = FALSE)
}
