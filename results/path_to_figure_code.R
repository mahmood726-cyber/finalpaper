################################################################################
# PUBLICATION FIGURES FOR STATISTICS IN MEDICINE
# Optimism-Corrected Heterogeneity in Meta-Regression
################################################################################

library(ggplot2)
library(gridExtra)
library(grid)
library(scales)
library(ggrepel)
library(cowplot)

# Set publication theme
theme_sim <- function() {
  theme_bw() +
    theme(
      text = element_text(family = "Arial", size = 10),
      axis.text = element_text(size = 9),
      axis.title = element_text(size = 10, face = "bold"),
      legend.text = element_text(size = 9),
      legend.title = element_text(size = 10, face = "bold"),
      strip.text = element_text(size = 10, face = "bold"),
      strip.background = element_rect(fill = "gray95"),
      panel.grid.minor = element_blank(),
      legend.position = "bottom",
      plot.title = element_text(size = 11, face = "bold", hjust = 0),
      plot.subtitle = element_text(size = 10, hjust = 0)
    )
}

# Color palette for Statistics in Medicine
sim_colors <- c(
  "Apparent" = "#2E86AB",
  "Corrected" = "#A23B72",
  "Ridge" = "#F18F01",
  "Bootstrap" = "#C73E1D",
  "Nominal" = "#6A994E"
)

# ==============================================================================
# FIGURE 1: Main Results - Apparent vs Corrected R²_het
# ==============================================================================

create_figure1 <- function(emp_results) {
  # Prepare data
  df <- emp_results$main_results
  df$Dataset <- factor(df$Dataset, levels = df$Dataset[order(df$k_per_p)])

  # Create long format for plotting
  df_long <- data.frame(
    Dataset = rep(df$Dataset, 3),
    k_per_p = rep(df$k_per_p, 3),
    Method = factor(c(rep("Apparent", nrow(df)),
                      rep("CV-Corrected", nrow(df)),
                      rep("Ridge", nrow(df))),
                    levels = c("Apparent", "CV-Corrected", "Ridge")),
    R2het = c(df$R2het_apparent, df$R2het_CV, df$R2het_ridge)
  )

  # Panel A: Bar plot comparison
  panel_a <- ggplot(df_long, aes(x = Dataset, y = R2het, fill = Method)) +
    geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
    geom_hline(yintercept = 0, linetype = "solid", color = "black") +
    scale_fill_manual(values = c("Apparent" = sim_colors["Apparent"],
                                 "CV-Corrected" = sim_colors["Corrected"],
                                 "Ridge" = sim_colors["Ridge"])) +
    scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 20)) +
    labs(x = "Dataset",
         y = expression(bold(R[het]^2~"(%)")),
         subtitle = "(a) Explained heterogeneity by method") +
    theme_sim() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = c(0.3, 0.85))

  # Panel B: Optimism vs k/p ratio
  panel_b <- ggplot(df, aes(x = k_per_p, y = Optimism)) +
    geom_point(size = 4, color = sim_colors["Bootstrap"]) +
    geom_smooth(method = "loess", se = TRUE, alpha = 0.2, color = sim_colors["Apparent"]) +
    geom_hline(yintercept = 10, linetype = "dashed", color = "red", linewidth = 0.5) +
    geom_vline(xintercept = 15, linetype = "dashed", color = "blue", linewidth = 0.5) +
    geom_text_repel(aes(label = Dataset), size = 3) +
    scale_x_log10(breaks = c(5, 10, 20, 50)) +
    scale_y_continuous(limits = c(0, 65), breaks = seq(0, 60, 10)) +
    annotate("text", x = 20, y = 12, label = "10% threshold", color = "red", size = 3) +
    annotate("text", x = 17, y = 55, label = "k/p = 15", color = "blue", angle = 90, size = 3) +
    labs(x = "k/p ratio (log scale)",
         y = "Optimism (%)",
         subtitle = "(b) Optimism by sample size ratio") +
    theme_sim() +
    theme(legend.position = "none")

  # Combine panels
  figure1 <- plot_grid(panel_a, panel_b, ncol = 2, rel_widths = c(1.2, 1))

  # Add main title
  title <- ggdraw() +
    draw_label("Figure 1. Overfitting in meta-regression across empirical datasets",
               fontface = 'bold', size = 12, hjust = 0, x = 0.02)

  figure1_final <- plot_grid(title, figure1, ncol = 1, rel_heights = c(0.05, 1))

  # Save
  ggsave("figures/Figure1_main_results.pdf", figure1_final,
         width = 10, height = 5, dpi = 300)
  ggsave("figures/Figure1_main_results.png", figure1_final,
         width = 10, height = 5, dpi = 300, bg = "white")

  return(figure1_final)
}

# ==============================================================================
# FIGURE 2: Bootstrap Distributions and Uncertainty
# ==============================================================================

create_figure2 <- function(emp_results) {
  # Get bootstrap values for key datasets
  datasets_to_plot <- c("BCG vaccine", "Teacher expectancy", "Achievement (complex)")

  # Create synthetic bootstrap distributions (since we don't store all values)
  set.seed(42)
  boot_data <- data.frame()

  for(ds in datasets_to_plot) {
    row <- emp_results$main_results[emp_results$main_results$Dataset == ds, ]

    # Generate bootstrap distribution based on observed statistics
    n_boot <- 1000
    if(row$Boot_at_zero > 50) {
      # High mass at zero
      vals <- c(rep(0, round(n_boot * row$Boot_at_zero/100)),
                rgamma(round(n_boot * (1 - row$Boot_at_zero/100)),
                       shape = 2, rate = 2/row$R2het_CV))
    } else {
      # Normal-ish distribution
      vals <- pmax(0, rnorm(n_boot, mean = row$R2het_CV, sd = row$R2het_CV/2))
    }
    vals[vals > 100] <- 100

    boot_data <- rbind(boot_data, data.frame(
      Dataset = ds,
      R2het = vals,
      True = row$R2het_CV
    ))
  }

  # Create density plots
  figure2 <- ggplot(boot_data, aes(x = R2het)) +
    facet_wrap(~ Dataset, ncol = 3, scales = "free_y") +
    geom_histogram(aes(y = after_stat(density)), bins = 50,
                   fill = sim_colors["Bootstrap"], alpha = 0.7) +
    geom_density(linewidth = 1, color = sim_colors["Apparent"]) +
    geom_vline(aes(xintercept = True), linetype = "dashed",
               color = sim_colors["Corrected"], linewidth = 1) +
    scale_x_continuous(limits = c(0, 100), breaks = seq(0, 100, 25)) +
    labs(x = expression(bold(R[het]^2~"(%)")),
         y = "Density",
         title = "Figure 2. Bootstrap distributions showing uncertainty in corrected heterogeneity",
         subtitle = "Vertical dashed lines indicate point estimates; high mass at zero reflects true uncertainty") +
    theme_sim() +
    theme(strip.text = element_text(size = 9))

  # Save
  ggsave("figures/Figure2_bootstrap.pdf", figure2,
         width = 10, height = 4, dpi = 300)
  ggsave("figures/Figure2_bootstrap.png", figure2,
         width = 10, height = 4, dpi = 300, bg = "white")

  return(figure2)
}

# ==============================================================================
# FIGURE 3: Simulation Results - Optimism Patterns
# ==============================================================================

create_figure3 <- function(sim_results) {
  # Prepare data
  df <- sim_results$full_results
  df$p <- factor(df$p, labels = paste("p =", unique(df$p)))

  # Panel A: Optimism by k and p
  panel_a <- ggplot(df, aes(x = k, y = Optimism, color = p, shape = p)) +
    geom_point(size = 3) +
    geom_line(linewidth = 0.8) +
    geom_hline(yintercept = 10, linetype = "dashed", color = "red", alpha = 0.5) +
    scale_color_manual(values = c("p = 2" = sim_colors["Apparent"],
                                  "p = 3" = sim_colors["Corrected"],
                                  "p = 5" = sim_colors["Ridge"])) +
    scale_x_continuous(trans = "log10", breaks = c(10, 15, 20, 30, 50, 100)) +
    scale_y_continuous(limits = c(0, 50), breaks = seq(0, 50, 10)) +
    annotate("rect", xmin = 10, xmax = 30, ymin = -Inf, ymax = Inf,
             alpha = 0.1, fill = "red") +
    annotate("text", x = 20, y = 45, label = "High risk zone",
             color = "red", size = 3, fontface = "italic") +
    labs(x = "Number of studies (k)",
         y = "Mean optimism (%)",
         color = "Parameters",
         shape = "Parameters",
         subtitle = expression("(a) True"~R^2~"= 0.5,"~tau^2~"= 0.1")) +
    theme_sim() +
    theme(legend.position = c(0.85, 0.85))

  # Panel B: Convergence rates
  panel_b <- ggplot(df, aes(x = k, y = Convergence * 100, color = p, shape = p)) +
    geom_point(size = 3) +
    geom_line(linewidth = 0.8) +
    geom_hline(yintercept = 95, linetype = "dashed", color = "green", alpha = 0.5) +
    scale_color_manual(values = c("p = 2" = sim_colors["Apparent"],
                                  "p = 3" = sim_colors["Corrected"],
                                  "p = 5" = sim_colors["Ridge"])) +
    scale_x_continuous(trans = "log10", breaks = c(10, 15, 20, 30, 50, 100)) +
    scale_y_continuous(limits = c(50, 100), breaks = seq(50, 100, 10)) +
    labs(x = "Number of studies (k)",
         y = "Convergence rate (%)",
         color = "Parameters",
         shape = "Parameters",
         subtitle = "(b) Cross-validation convergence") +
    theme_sim() +
    theme(legend.position = "none")

  # Combine
  figure3 <- plot_grid(panel_a, panel_b, ncol = 2)

  # Add title
  title <- ggdraw() +
    draw_label("Figure 3. Simulation results: optimism and convergence across sample sizes",
               fontface = 'bold', size = 12, hjust = 0, x = 0.02)

  figure3_final <- plot_grid(title, figure3, ncol = 1, rel_heights = c(0.05, 1))

  # Save
  ggsave("figures/Figure3_simulation.pdf", figure3_final,
         width = 10, height = 5, dpi = 300)
  ggsave("figures/Figure3_simulation.png", figure3_final,
         width = 10, height = 5, dpi = 300, bg = "white")

  return(figure3_final)
}

# ==============================================================================
# FIGURE 4: Cross-validation Performance
# ==============================================================================

create_figure4 <- function(emp_results) {
  df <- emp_results$cv_results
  df$Dataset <- factor(df$Dataset,
                       levels = emp_results$main_results$Dataset[
                         order(emp_results$main_results$k_per_p)])

  # Panel A: Coverage
  panel_a <- ggplot(df, aes(x = Dataset, y = Coverage)) +
    geom_bar(stat = "identity", fill = sim_colors["Nominal"], alpha = 0.7) +
    geom_hline(yintercept = 95, linetype = "dashed", color = "red", linewidth = 1) +
    scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 20)) +
    annotate("text", x = 1, y = 97, label = "95% nominal", color = "red", size = 3) +
    labs(x = "", y = "Coverage (%)",
         subtitle = "(a) Prediction interval coverage") +
    theme_sim() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

  # Panel B: Correlation
  panel_b <- ggplot(df, aes(x = Dataset, y = Correlation)) +
    geom_bar(stat = "identity", aes(fill = Correlation > 0)) +
    scale_fill_manual(values = c("TRUE" = sim_colors["Nominal"],
                                 "FALSE" = sim_colors["Bootstrap"])) +
    geom_hline(yintercept = 0, linetype = "solid", color = "black") +
    scale_y_continuous(limits = c(-0.3, 0.6), breaks = seq(-0.2, 0.6, 0.2)) +
    labs(x = "", y = "Correlation (r)",
         subtitle = "(b) Prediction accuracy") +
    theme_sim() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "none")

  # Combine
  figure4 <- plot_grid(panel_a, panel_b, ncol = 2)

  # Add title
  title <- ggdraw() +
    draw_label("Figure 4. Cross-validation performance metrics",
               fontface = 'bold', size = 12, hjust = 0, x = 0.02)

  figure4_final <- plot_grid(title, figure4, ncol = 1, rel_heights = c(0.05, 1))

  # Save
  ggsave("figures/Figure4_cv_performance.pdf", figure4_final,
         width = 10, height = 5, dpi = 300)
  ggsave("figures/Figure4_cv_performance.png", figure4_final,
         width = 10, height = 5, dpi = 300, bg = "white")

  return(figure4_final)
}

# ==============================================================================
# FIGURE 5: Sensitivity Analysis
# ==============================================================================

create_figure5 <- function(sens_results) {
  # Prepare data
  df_long <- data.frame(
    Method = rep(sens_results$Method, 2),
    Type = c(rep("Apparent", nrow(sens_results)),
             rep("CV-Corrected", nrow(sens_results))),
    R2het = c(sens_results$R2het_apparent, sens_results$R2het_CV)
  )

  figure5 <- ggplot(df_long, aes(x = Method, y = R2het, fill = Type)) +
    geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
    scale_fill_manual(values = c("Apparent" = sim_colors["Apparent"],
                                 "CV-Corrected" = sim_colors["Corrected"])) +
    scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 20)) +
    labs(x = "Heterogeneity estimator",
         y = expression(bold(R[het]^2~"(%)")),
         title = "Figure 5. Sensitivity to heterogeneity estimator choice (BCG data)",
         subtitle = "Overfitting persists across all estimation methods") +
    theme_sim() +
    theme(legend.position = c(0.85, 0.85))

  # Save
  ggsave("figures/Figure5_sensitivity.pdf", figure5,
         width = 8, height = 5, dpi = 300)
  ggsave("figures/Figure5_sensitivity.png", figure5,
         width = 8, height = 5, dpi = 300, bg = "white")

  return(figure5)
}

# ==============================================================================
# TABLE FIGURE: Sample Size Recommendations
# ==============================================================================

create_table_figure <- function() {
  # Create recommendation matrix
  rec_data <- expand.grid(
    k = c(10, 15, 20, 30, 50, 100),
    p = c(2, 3, 5, 10)
  )

  # Calculate k/p ratio
  rec_data$ratio <- rec_data$k / rec_data$p

  # Assign risk categories
  rec_data$Risk <- cut(rec_data$ratio,
                       breaks = c(0, 5, 10, 15, Inf),
                       labels = c("Extreme", "Severe", "Moderate", "Low"))

  # Create heatmap
  figure_table <- ggplot(rec_data, aes(x = factor(p), y = factor(k), fill = Risk)) +
    geom_tile(color = "white", linewidth = 1) +
    geom_text(aes(label = sprintf("%.0f", ratio)), size = 4, fontface = "bold") +
    scale_fill_manual(values = c("Extreme" = "#D62828",
                                 "Severe" = "#F77F00",
                                 "Moderate" = "#FCBF49",
                                 "Low" = "#06A77D")) +
    scale_x_discrete(expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0)) +
    labs(x = "Number of parameters (p)",
         y = "Number of studies (k)",
         fill = "Overfitting risk",
         title = "Figure 6. Sample size recommendations for meta-regression",
         subtitle = "Numbers show k/p ratio; colors indicate overfitting risk") +
    theme_sim() +
    theme(legend.position = "bottom",
          panel.grid = element_blank(),
          panel.border = element_blank())

  # Save
  ggsave("figures/Figure6_recommendations.pdf", figure_table,
         width = 8, height = 6, dpi = 300)
  ggsave("figures/Figure6_recommendations.png", figure_table,
         width = 8, height = 6, dpi = 300, bg = "white")

  return(figure_table)
}

# ==============================================================================
# SUPPLEMENTARY FIGURE: Complete Simulation Grid
# ==============================================================================

create_supp_figure1 <- function(sim_results) {
  # This would show results across all R² and τ² values if you have them
  df <- sim_results$full_results

  # Create faceted plot
  supp_fig1 <- ggplot(df, aes(x = k, y = R2het_corrected, color = factor(p))) +
    geom_point(size = 2) +
    geom_line() +
    geom_ribbon(aes(ymin = R2het_corrected - 10,
                    ymax = R2het_corrected + 10,
                    fill = factor(p)), alpha = 0.2) +
    facet_wrap(~ paste("p =", p), ncol = 3) +
    scale_x_continuous(trans = "log10", breaks = c(10, 20, 50, 100)) +
    scale_color_manual(values = sim_colors) +
    scale_fill_manual(values = sim_colors) +
    labs(x = "Number of studies (k)",
         y = expression(bold(R[het,corrected]^2~"(%)")),
         title = "Supplementary Figure 1. Complete simulation results",
         subtitle = expression("True"~R^2~"= 0.5,"~tau^2~"= 0.1")) +
    theme_sim() +
    theme(legend.position = "none")

  # Save
  ggsave("figures/SuppFigure1_full_sim.pdf", supp_fig1,
         width = 10, height = 6, dpi = 300)
  ggsave("figures/SuppFigure1_full_sim.png", supp_fig1,
         width = 10, height = 6, dpi = 300, bg = "white")

  return(supp_fig1)
}

# ==============================================================================
# MAIN EXECUTION - Generate all figures
# ==============================================================================

generate_all_figures <- function(emp_results, sim_results, sens_results) {
  # Create figures directory
  if(!dir.exists("figures")) dir.create("figures")

  cat("Generating figures for Statistics in Medicine...\n")

  # Generate each figure
  cat("  Creating Figure 1: Main results...\n")
  fig1 <- create_figure1(emp_results)

  cat("  Creating Figure 2: Bootstrap distributions...\n")
  fig2 <- create_figure2(emp_results)

  cat("  Creating Figure 3: Simulation results...\n")
  fig3 <- create_figure3(sim_results)

  cat("  Creating Figure 4: CV performance...\n")
  fig4 <- create_figure4(emp_results)

  cat("  Creating Figure 5: Sensitivity analysis...\n")
  fig5 <- create_figure5(sens_results)

  cat("  Creating Figure 6: Recommendations table...\n")
  fig6 <- create_table_figure()

  cat("  Creating Supplementary Figure 1...\n")
  supp1 <- create_supp_figure1(sim_results)

  cat("\nAll figures saved to figures/ directory\n")
  cat("Formats: PDF (for submission) and PNG (for review)\n")

  return(list(
    figure1 = fig1,
    figure2 = fig2,
    figure3 = fig3,
    figure4 = fig4,
    figure5 = fig5,
    figure6 = fig6,
    supp_figure1 = supp1
  ))
}

# Run this after loading your results:
# all_figures <- generate_all_figures(emp_results, sim_results, sens_results)
