################################################################################
# 04_figures.R
################################################################################
# Aim: Plot predictive performance of each method for every scenario.
#
# Requires: output from 03_summarise_results.R
#
# Output (in output/figures/results/):
#   <group>_N<N_val>_Yprev<Y_prev>_patchwork.pdf/.svg
#       one combined figure per group of mechanisms (figure_groups) x sample
#       size x outcome prevalence; one row per mechanism, one column per
#       measure (plot_measures)
#   <mechanism>_<N_val>_<measure>.svg
#       individual panels for the main scenario (main_scenario)
#
# Each panel shows the mean across iterations (point), 95% CI from all iterations
# percentiles across iterations (bar) and each iteration's estimate (crosses).
# The Fully Observed model does not depend on missingness, so it is shown in
# the lowest-missingness panel only.
#
# Run from the project root. Settings (labels, colours, axis limits) are in
# R/settings.R.
################################################################################

source(file.path("R", "settings.R"))
library(dplyr)
library(ggplot2)
library(patchwork)
library(svglite)  # for .svg output

dir.create(results_fig_dir, showWarnings = FALSE, recursive = TRUE)

load(file.path(summary_dir, "AllIter.Rdata"))     # combined_df
load(file.path(summary_dir, "LongFormat.Rdata"))  # summarised_df_long

load(file.path(summary_dir, "Degradation_AllIter.Rdata"))     # combined_df
load(file.path(summary_dir, "Degradation_LongFormat.Rdata"))  # summarised_df_long

################################################################################
# 1. Show Fully Observed model in the lowest-missingness panel only
################################################################################
hide_fully_observed <- function(df) {
  df %>% filter(!(Model == "Predictions_CRI" & R_prev != min(R_prev)))
}
combined_df        <- hide_fully_observed(combined_df)
summarised_df_long <- hide_fully_observed(summarised_df_long)

################################################################################
# 2. Plotting functions
################################################################################

## One panel: one mechanism x one measure, faceted by missingness
## Note: this is plotting the mean but can plot the median too
make_measure_plot <- function(summary_sub, iter_sub, m, fixed_axis) {

  p <- ggplot(summary_sub %>% filter(Measure == m$column),
              aes(x = AVG, y = Method, colour = Method)) +
    geom_point(size = 3) +
    geom_errorbar(aes(xmin = LCI, xmax = UCI), width = 0.8) +
    geom_point(data = iter_sub,
               aes(x = .data[[m$column]], y = Method),
               shape = 4, alpha = 0.5,
               position = position_jitter(width = 0.0001, seed = 1)) +
    labs(x = m$title,
         y = "Proportion of rows missing",
         colour = "Method (mean and 95% confidence interval across 200 iterations)") +
    facet_grid(Missingness ~ ., scales = "fixed", switch = "both") +
    scale_colour_manual(values = method_colours, drop = FALSE) +
    theme_minimal() +
    theme(legend.position  = "right",
          strip.text       = element_text(size = 14),
          strip.placement  = "outside",
          strip.background = element_blank(),
          axis.title.x     = element_text(size = 16, face = "bold", margin = margin(t = 10)),
          axis.title.y     = element_text(size = 16, face = "bold", margin = margin(r = 10)),
          plot.title       = element_text(size = 16, face = "bold"),
          axis.text.x      = element_text(size = 12),
          axis.text.y      = element_blank(),
          axis.ticks.y     = element_blank())

  if (!is.null(m$ref)) {
    p <- p + geom_vline(xintercept = m$ref, linetype = "dashed", colour = "grey30")
  }

  ## Fixed axis for the main scenario. coord_cartesian() zooms without
  ## dropping data, so bars extending past the limits are clipped rather than
  ## removed.
  if (fixed_axis) {
    p <- p +
      scale_x_continuous(breaks = seq(floor(m$xlim[1] / m$by) * m$by,
                                      ceiling(m$xlim[2] / m$by) * m$by,
                                      by = m$by)) +
      coord_cartesian(xlim = m$xlim)
  }

  p
}

## Combined figure: rows = mechanisms in the group, columns = measures
make_patchwork <- function(plots, mechanisms, title) {

  n_measures <- length(plot_measures)

  ## Row label on the third panel of each row (as in the original figures)
  tags <- unlist(lapply(mechanisms, function(mech) {
    t <- rep("", n_measures)
    t[min(3, n_measures)] <- mechanism_labels[[mech]]
    t
  }))

  wrap_plots(plots, ncol = n_measures) +
    plot_layout(guides = "collect", axes = "collect_y") +
    plot_annotation(
      title      = title,
      tag_levels = list(tags),
      theme = theme(plot.title        = element_text(size = 18, face = "bold", hjust = 0.5),
                    plot.tag          = element_text(size = 20, face = "bold", angle = 90, vjust = 0.5),
                    plot.tag.position = "left")
    ) &
    theme(legend.position = "bottom",
          axis.title.x    = element_text(size = 12),
          axis.title.y    = element_text(size = 12),
          plot.title      = element_text(size = 12))
}

################################################################################
# 3. Create figures for every sample size and prevalence
################################################################################
scenarios <- summarised_df_long %>% distinct(N_val, Y_prev, samplesize, Prevalence)

for (k in seq_len(nrow(scenarios))) {

  sc <- scenarios[k, ]
  is_main <- sc$N_val == main_scenario$N_val && sc$Y_prev == main_scenario$Y_prev
  n_label <- format(sc$N_val, scientific = FALSE)

  summary_sc <- summarised_df_long %>% filter(N_val == sc$N_val, Y_prev == sc$Y_prev)
  iter_sc    <- combined_df        %>% filter(N_val == sc$N_val, Y_prev == sc$Y_prev)

  for (group_name in names(figure_groups)) {

    mechanisms <- intersect(figure_groups[[group_name]], unique(summary_sc$mechanism))
    if (length(mechanisms) == 0) next

    plots <- list()
    for (mech in mechanisms) {
      for (measure_name in names(plot_measures)) {

        p <- make_measure_plot(summary_sub = summary_sc %>% filter(mechanism == mech),
                               iter_sub    = iter_sc    %>% filter(mechanism == mech),
                               m           = plot_measures[[measure_name]],
                               fixed_axis  = is_main) ## Fixed but change to is_main if want to vary
        plots[[paste(mech, measure_name, sep = "_")]] <- p

        if (is_main) {
          ggsave(file.path(results_fig_dir,
                           paste0(mech, "_", n_label, "_", measure_name, ".svg")),
                 plot = p, width = 8, height = 6, dpi = 300)
        }
      }
    }

    fig <- make_patchwork(plots, mechanisms,
                          title = paste0("Model Performance Across Missingness Mechanisms (",
                                         sc$samplesize, ", outcome prevalence ", sc$Prevalence, ")"))

    file_stub <- file.path(results_fig_dir,
                           paste0(group_name, "_N", n_label, "_Yprev", sc$Y_prev, "_patchwork"))
    ggsave(paste0(file_stub, ".pdf"), plot = fig, width = 14, height = 5 * length(mechanisms))
    ggsave(paste0(file_stub, ".svg"), plot = fig, width = 14, height = 5 * length(mechanisms))
    ggsave(paste0(file_stub, ".png"), plot = fig, width = 14, height = 5 * length(mechanisms))
    
    message("Saved ", basename(file_stub))
  }
}


################################################################################
# 4.Create figures of performance degradation
################################################################################
## Create dataset for plotting from degradation
plot_degradation <- degradation_df_long %>%
  filter(Method != "Fully Observed") %>%
  mutate(
    Method = factor(
      Method,
      levels = rev(c("Regression Imputation",
                     "Reference Values",
                     "Pattern sub-model",
                     "XGBoost"))
    ),
    Measure = factor(
      Measure,
      levels = c("AUC", "Brier_scaled", "Cal_Int", "Cal_Slope"),
      labels = c("C-Statistic", "Scaled Brier Score",
                 "Calibration Intercept", "Calibration Slope")
    ),


    Mechanism = factor(
      Mechanism,
      levels = c("MCAR", "MAR", "MNAR-X", "MNAR-XY")
    )
  )


### This code creates a plotting function that can be run for each prevalence/Sample size 
plot_degradation_fnc <- function(prevalence, mechanism_value,
                                 sample_size) {
  
  # Calculate common axis ranges across all four mechanisms
  axis_ranges <- plot_degradation %>%
    filter(Y_prev == prevalence,
           N_val == sample_size) %>%
    group_by(Measure) %>%
    summarise(
      lower = min(c(0, AVG, AVG - 1.96 * MCSE), na.rm = TRUE),
      upper = max(c(0, AVG, AVG + 1.96 * MCSE), na.rm = TRUE),
      .groups = "drop"
    )
  
  # Plot individual missingness mechanism
  plot_degradation %>%
    filter(Y_prev == prevalence,
           N_val == sample_size,
           mechanism == mechanism_value) %>%
    
    ggplot(aes(x = AVG,
               y = Method,
               colour = Method)) +
    
    # Ensure consistent axis ranges across mechanisms
    geom_blank(
      data = axis_ranges,
      aes(x = lower),
      inherit.aes = FALSE
    ) +
    
    geom_blank(
      data = axis_ranges,
      aes(x = upper),
      inherit.aes = FALSE
    ) +
    
    # Fully observed comparator reference line
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      colour = "grey40"
    ) +
    
    # 95% Monte Carlo confidence intervals
    # Empirical 95% simulation intervals
    geom_errorbar(
      aes(xmin = LCI, xmax = UCI),
      orientation = "y",
      width = 0.8,
      linewidth = 0.6
    ) +
    
    geom_point(size = 3) +
    
    geom_point(size = 2) +
    
    facet_grid(
      Missingness ~ Measure,
      scales = "free_x"
    ) +
    
    scale_colour_manual(
      values = method_colours,
      drop = FALSE
    ) +
    
    scale_x_continuous(
      labels = scales::label_number(accuracy = 0.001),
      n.breaks = 4
    ) +
    
    labs(
      x = "Mean performance degradation",
      y = NULL,
      title = mechanism_labels[mechanism_value]
    ) +
    
    theme_bw(base_size = 12) +
    
    theme(
      legend.position = "none",
      strip.background = element_rect(fill = "grey95"),
      strip.text = element_text(face = "bold"),
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_blank(),
      panel.spacing = unit(0.8, "lines"),
      axis.text.x = element_text(angle = 45, hjust = 1),
      plot.title = element_text(face = "bold", hjust = 0.5)
    )
}

## Add a caption 
degradation_caption <- paste0(
  "Points represent mean performance degradation across each simulation ",
  "iterations between the missing data strategy model and fully observed model",
  " With 95% confidence intervals",
  "Positive values indicate worse performance for AUC and scaled Brier ",
  "score. Calibration measures represent signed differences."
)


##########################################################################
# Run code to create plots and combine in patchwork
##########################################################################
## This next snippet of code runs through all sample sizes and mechanisms to create plots

dir.create(results_fig_dir, showWarnings = FALSE, recursive = TRUE)

for (sample_size in c(500, 10000, 100000)) {
  
  for (prevalence in c(0.01, 0.10)) {
    
    ##########################################################################
    # Create individual plots per missingness mechanism
    ##########################################################################
    
    p_MCAR <- plot_degradation_fnc(
      prevalence, "MCAR", sample_size
    )
    
    p_MAR <- plot_degradation_fnc(
      prevalence, "MAR", sample_size
    )
    
    p_MNARX <- plot_degradation_fnc(
      prevalence, "MNAR_NoU", sample_size
    )
    
    p_MNARXY <- plot_degradation_fnc(
      prevalence, "MNAR", sample_size
    )
    
    
    ##########################################################################
    # Combine plots using patchwork
    ##########################################################################
    
    fig <- (
      p_MCAR /
        p_MAR /
        p_MNARX /
        p_MNARXY
    ) +
      plot_annotation(
        
        title = paste0(
          "Outcome prevalence: ", prevalence * 100, "%"
        ),
        
        subtitle = paste0(
          "N = ",
          format(sample_size,
                 big.mark = ",",
                 scientific = FALSE,
                 trim = TRUE)
        ),
        
      #  caption = degradation_caption,
        
        tag_levels = "A",
        
        theme = theme(
          plot.title = element_text(
            face = "bold",
            size = 14
          ),
          plot.subtitle = element_text(size = 12),
          plot.caption = element_text(
            size = 10,
            hjust = 0,
            lineheight = 1.2
          )
        )
      )
    
    
    ##########################################################################
    # Display figure
    ##########################################################################
    
    print(fig)
    
    
    ##########################################################################
    # Define filename
    ##########################################################################
    
    file_stub <- file.path(
      results_fig_dir,
      paste0(
        "Degradation_N", sample_size,
        "_Yprev", sprintf("%.2f", prevalence),
        "_patchwork"
      )
    )
    
    
    ##########################################################################
    # Save figure in PDF, SVG and PNG formats
    ##########################################################################
    
    for (ext in c("pdf", "svg", "png")) {
      
      ggsave(
        filename = paste0(file_stub, ".", ext),
        plot = fig,
        width = 14,
        height = 16,
        units = "in",
        dpi = 300
      )
    }
    
    message(
      "Saved degradation figure: N = ", sample_size,
      ", outcome prevalence = ", prevalence * 100, "%"
    )
  }
}




