################################################################################
### 00 Prepare data: complete vital sign variables
################################################################################
## Creates the overall mean/median of each vital sign and the
## *_CompletewithImputation variables (observed value, otherwise the overall
## mean). These are used by 02_regression_imputation.R and
## 03_pattern_submodels.R. Run via run_all.R.

####################################################################
## Create Complete Variables in each dataset
####################################################################
## Overall mean and median
development_dataset <- development_dataset %>%
  ungroup() %>%
  mutate(
    Temp_overallmean = mean(Temp, na.rm = TRUE),
    Temp_overallmedian = median(Temp, na.rm = TRUE),
    Pulse_overallmean = mean(Pulse, na.rm = TRUE),
    Pulse_overallmedian = median(Pulse, na.rm = TRUE),
    SystolicBP_overallmean = mean(SystolicBP, na.rm = TRUE),
    SystolicBP_overallmedian = median(SystolicBP, na.rm = TRUE),
    DiastolicBP_overallmean = mean(DiastolicBP, na.rm = TRUE),
    DiastolicBP_overallmedian = median(DiastolicBP, na.rm = TRUE),
    O2Saturations_overallmean = mean(O2Saturations, na.rm = TRUE),
    O2Saturations_overallmedian = median(O2Saturations, na.rm = TRUE),
    Resps_overallmean = mean(Resps, na.rm = TRUE),
    Resps_overallmedian = median(Resps, na.rm = TRUE))


vitals <- c("Temp", "Pulse", "SystolicBP", "DiastolicBP", "O2Saturations", "Resps")

# Long format: one row per patient-vital
vitals_long <- development_dataset %>%
  ungroup() %>%
  select(all_of(vitals)) %>%
  pivot_longer(everything(), names_to = "vital", values_to = "value") %>%
  filter(!is.na(value))

# Mean and median for each vital
vitals_summary <- vitals_long %>%
  group_by(vital) %>%
  summarise(Mean = mean(value), Median = median(value)) %>%
  pivot_longer(c(Mean, Median), names_to = "stat", values_to = "x")

# Plot
vitals_histograms <- ggplot(vitals_long, aes(x = value)) +
  geom_histogram(bins = 30, fill = "grey75", colour = "white") +
  geom_vline(data = vitals_summary,
             aes(xintercept = x, colour = stat, linetype = stat),
             linewidth = 0.9) +
  facet_wrap(~ vital, scales = "free") +
  scale_colour_manual(values = c(Mean = "firebrick", Median = "steelblue")) +
  labs(x = NULL, y = "Count", colour = NULL, linetype = NULL) +
  theme_minimal() +
  theme(legend.position = "top")

### Store figures/descriptive summaries 
save_figure(vitals_histograms, "Development_vitals_histograms", figures_descriptive_dir, width = 10, height = 6)
write.csv(vitals_summary, file.path(tables_dir, "Development_Descriptive_VitalSigns_MeanMedian.csv"), row.names = FALSE)

## Fill in missing vital signs with the overall mean
development_dataset <- development_dataset %>%
  arrange(EntityID, obs_timedate) %>%
  group_by(EntityID) %>%
  mutate(Temp_CompletewithImputation = coalesce(Temp, Temp_overallmean),
         Pulse_CompletewithImputation = coalesce(Pulse, Pulse_overallmean),
         Resps_CompletewithImputation = coalesce(Resps, Resps_overallmean),
         SystolicBP_CompletewithImputation = coalesce(SystolicBP, SystolicBP_overallmean),
         DiastolicBP_CompletewithImputation = coalesce(DiastolicBP, DiastolicBP_overallmean),
         O2Saturations_CompletewithImputation = coalesce(O2Saturations, O2Saturations_overallmean)) %>%
  ungroup()

## Sense check
development_dataset %>% select(Temp_CompletewithImputation, Temp, Temp_overallmean) %>% sample_n(5)
development_dataset %>% select(Pulse_CompletewithImputation, Pulse, Pulse_overallmean) %>% sample_n(5)
development_dataset %>% select(Resps_CompletewithImputation, Resps, Resps_overallmean) %>% sample_n(5)
development_dataset %>% select(SystolicBP_CompletewithImputation, SystolicBP, SystolicBP_overallmean) %>% sample_n(5)
development_dataset %>% select(DiastolicBP_CompletewithImputation, DiastolicBP, DiastolicBP_overallmean) %>% sample_n(5)
development_dataset %>% select(O2Saturations_CompletewithImputation, O2Saturations, O2Saturations_overallmean) %>% sample_n(5)

##
####################################################################
## Create Complete Variables in each dataset
####################################################################
## Overall mean and median
validation_dataset <- validation_dataset %>%
  ungroup() %>%
  mutate(
    Temp_overallmean = mean(Temp, na.rm = TRUE),
    Temp_overallmedian = median(Temp, na.rm = TRUE),
    Pulse_overallmean = mean(Pulse, na.rm = TRUE),
    Pulse_overallmedian = median(Pulse, na.rm = TRUE),
    SystolicBP_overallmean = mean(SystolicBP, na.rm = TRUE),
    SystolicBP_overallmedian = median(SystolicBP, na.rm = TRUE),
    DiastolicBP_overallmean = mean(DiastolicBP, na.rm = TRUE),
    DiastolicBP_overallmedian = median(DiastolicBP, na.rm = TRUE),
    O2Saturations_overallmean = mean(O2Saturations, na.rm = TRUE),
    O2Saturations_overallmedian = median(O2Saturations, na.rm = TRUE),
    Resps_overallmean = mean(Resps, na.rm = TRUE),
    Resps_overallmedian = median(Resps, na.rm = TRUE))


vitals <- c("Temp", "Pulse", "SystolicBP", "DiastolicBP", "O2Saturations", "Resps")

# Long format: one row per patient-vital
vitals_long <- validation_dataset %>%
  ungroup() %>%
  select(all_of(vitals)) %>%
  pivot_longer(everything(), names_to = "vital", values_to = "value") %>%
  filter(!is.na(value))

# Mean and median for each vital
vitals_summary <- vitals_long %>%
  group_by(vital) %>%
  summarise(Mean = mean(value), Median = median(value)) %>%
  pivot_longer(c(Mean, Median), names_to = "stat", values_to = "x")

# Plot
vitals_histograms <- ggplot(vitals_long, aes(x = value)) +
  geom_histogram(bins = 30, fill = "grey75", colour = "white") +
  geom_vline(data = vitals_summary,
             aes(xintercept = x, colour = stat, linetype = stat),
             linewidth = 0.9) +
  facet_wrap(~ vital, scales = "free") +
  scale_colour_manual(values = c(Mean = "firebrick", Median = "steelblue")) +
  labs(x = NULL, y = "Count", colour = NULL, linetype = NULL) +
  theme_minimal() +
  theme(legend.position = "top")

## Store summaries for use later 
save_figure(vitals_histograms, "Validation_vitals_histograms", figures_descriptive_dir, width = 10, height = 6)
write.csv(vitals_summary, file.path(tables_dir, "ValidationDescriptive_VitalSigns_MeanMedian.csv"), row.names = FALSE)

## Fill in missing vital signs with the overall mean
validation_dataset <- validation_dataset %>%
  arrange(EntityID, obs_timedate) %>%
  group_by(EntityID) %>%
  mutate(Temp_CompletewithImputation = coalesce(Temp, Temp_overallmean),
         Pulse_CompletewithImputation = coalesce(Pulse, Pulse_overallmean),
         Resps_CompletewithImputation = coalesce(Resps, Resps_overallmean),
         SystolicBP_CompletewithImputation = coalesce(SystolicBP, SystolicBP_overallmean),
         DiastolicBP_CompletewithImputation = coalesce(DiastolicBP, DiastolicBP_overallmean),
         O2Saturations_CompletewithImputation = coalesce(O2Saturations, O2Saturations_overallmean)) %>%
  ungroup()

## Sense check
validation_dataset %>% select(Temp_CompletewithImputation, Temp, Temp_overallmean) %>% sample_n(5)
validation_dataset %>% select(Pulse_CompletewithImputation, Pulse, Pulse_overallmean) %>% sample_n(5)
validation_dataset %>% select(Resps_CompletewithImputation, Resps, Resps_overallmean) %>% sample_n(5)
validation_dataset %>% select(SystolicBP_CompletewithImputation, SystolicBP, SystolicBP_overallmean) %>% sample_n(5)
validation_dataset %>% select(DiastolicBP_CompletewithImputation, DiastolicBP, DiastolicBP_overallmean) %>% sample_n(5)
validation_dataset %>% select(O2Saturations_CompletewithImputation, O2Saturations, O2Saturations_overallmean) %>% sample_n(5)
