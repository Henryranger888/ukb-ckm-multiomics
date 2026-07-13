# Volcano Plots for Winsorized Omics Data
# Metabolomics: truncated axes for extreme effects
# Proteomics: capped at ±2 for effects
# Y-axis: original p-value; Significance coloring: BH-FDR < 0.05

library(ggplot2)
library(dplyr)
library(patchwork)
library(ggrepel)  # For text annotations

# Color palette
BLUE <- "#3498DB"   # significant protective (left side - HR < 1 / negative effect)
RED  <- "#E74C3C"   # significant risk (right side - HR > 1 / positive effect)
GRAY <- "#C2C2C2"   # non-significant

setwd("/path/to/data/ukb_analysis")

# Define file paths - using latest adjusted versions from Dec 30
get_files <- function(omic_type) {
  suffix <- ifelse(omic_type == "metabolomics", "metabolomics", "proteomics")
  list(
    cox = list(
      Kidney = paste0("cox_penalized_results/kidney_cox_", suffix, "_penalized.csv"),
      CAD = paste0("cox_penalized_results/cad_cox_", suffix, "_penalized.csv"),
      T2DM = paste0("ridge_results/t2dm_cox_", suffix, "_results.csv")  # Use latest from ridge_results
    ),
    lm = list(
      BMI = paste0("ridge_results/bmi_lm_", suffix, "_results.csv"),
      LDL = paste0("ridge_results/ldl_adjusted_lm_", suffix, "_results.csv"),  # adjusted version
      HDL = paste0("ridge_results/hdl_lm_", suffix, "_results.csv"),
      TG = paste0("ridge_results/tg_lm_", suffix, "_results.csv"),
      SBP = paste0("ridge_results/sbp_adjusted_lm_", suffix, "_results.csv"),  # adjusted version
      DBP = paste0("ridge_results/dbp_adjusted_lm_", suffix, "_results.csv"),  # adjusted version
      eGFR_Slope = paste0("ridge_results/egfr_slope_lm_", suffix, "_results.csv")
    )
  )
}

# Trait display names for publication
trait_names <- list(
  "Kidney" = "Kidney Event",
  "CAD" = "Coronary Artery Disease",
  "T2DM" = "Type 2 Diabetes",
  "BMI" = "Body Mass Index",
  "LDL" = "LDL Cholesterol",
  "HDL" = "HDL Cholesterol",
  "TG" = "Triglycerides",
  "SBP" = "Systolic Blood Pressure",
  "DBP" = "Diastolic Blood Pressure",
  "eGFR_Slope" = "eGFR Slope"
)

# Function for METABOLOMICS volcano plot (publication quality)
create_volcano_metab <- function(data, effect_col, trait_name, effect_type = "Beta") {
  df <- data.frame(
    feature = data$feature,
    effect = data[[effect_col]],
    neg_log10_p = data$neg_log10_p,
    stringsAsFactors = FALSE
  )
  
  if (effect_type == "HR") {
    df$effect <- log(df$effect)
    effect_label <- expression(log(HR)~"per 1 SD increase")
  } else {
    effect_label <- expression(beta~"per 1 SD increase")
  }
  
  df <- df[is.finite(df$effect) & is.finite(df$neg_log10_p), ]
  
  # Standard cap values
  effect_cap <- 2    # Default cap at ±2
  p_cap <- 300       # Cap y-axis at 300
  
  # Special handling for Kidney and CAD: use specific x-axis caps
  if (trait_name == "Kidney") {
    effect_cap <- 0.15
    outliers <- df[abs(df$effect) > effect_cap, ]
    cat("    Kidney: Capping", nrow(outliers), "extreme points at ±", effect_cap, "\n")
  } else if (trait_name == "CAD") {
    effect_cap <- 0.15
    outliers <- df[abs(df$effect) > effect_cap, ]
    cat("    CAD: Capping", nrow(outliers), "extreme points at ±", effect_cap, "\n")
  }
  
  # Cap values for plotting
  df$effect_plot <- pmax(pmin(df$effect, effect_cap), -effect_cap)
  df$p_plot <- pmin(df$neg_log10_p, p_cap)
  
  # FDR correction for significance (consistent with Tier 2)
  df$pvalue <- 10^(-df$neg_log10_p)
  df$fdr <- p.adjust(df$pvalue, method = "fdr")
  df$fdr_sig <- df$fdr < 0.05
  
  # Find approximate threshold for FDR < 0.05 (for reference line)
  fdr_threshold_p <- max(df$pvalue[df$fdr_sig], na.rm = TRUE)
  fdr_thresh <- -log10(fdr_threshold_p)
  if (!is.finite(fdr_thresh)) fdr_thresh <- -log10(0.05)
  
  # Count significant
  n_total <- nrow(df)
  n_sig <- sum(df$fdr_sig)
  
  # Create significance factor for legend
  df$sig_label <- factor(
    case_when(
      df$fdr_sig & df$effect > 0 ~ "Risk",
      df$fdr_sig & df$effect < 0 ~ "Protective",
      TRUE ~ "NS"
    ),
    levels = c("Risk", "Protective", "NS")
  )
  
  # Count truncated points (for both effect and p-value)
  n_effect_trunc <- sum(abs(df$effect) > effect_cap)
  n_p_trunc <- sum(df$neg_log10_p > p_cap)
  
  # Top 10 by p-value for annotation (using real p, not capped)
  top10 <- df %>% arrange(desc(neg_log10_p)) %>% head(10)
  
  # Axis limits
  x_max <- max(abs(df$effect_plot), na.rm = TRUE) * 1.05
  y_max <- max(df$p_plot, na.rm = TRUE) * 1.1
  
  # Title and subtitle
  display_name <- ifelse(trait_name %in% names(trait_names), trait_names[[trait_name]], trait_name)
  subtitle_text <- paste0("N = ", n_total, " ; BH-FDR < 0.05 = ", n_sig)
  
  # Build caption only if truncation occurred
  caption_parts <- c()
  if (n_effect_trunc > 0) {
    caption_parts <- c(caption_parts, paste0("Effect sizes truncated at \u00b1", effect_cap, " (", n_effect_trunc, " points)"))
  }
  if (n_p_trunc > 0) {
    caption_parts <- c(caption_parts, paste0("-log10(P) capped at ", p_cap, " (", n_p_trunc, " points)"))
  }
  caption_text <- if (length(caption_parts) > 0) paste(caption_parts, collapse = "; ") else NULL
  
  p <- ggplot(df, aes(x = effect_plot, y = p_plot, color = sig_label)) +
    geom_point(data = subset(df, sig_label == "NS"), alpha = 0.25, size = 1) +
    geom_point(data = subset(df, sig_label == "Protective"), alpha = 0.7, size = 1.5) +
    geom_point(data = subset(df, sig_label == "Risk"), alpha = 0.7, size = 1.5) +
    scale_color_manual(
      values = c("Risk" = RED, "Protective" = BLUE, "NS" = GRAY),
      name = "Association",
      breaks = c("Risk", "Protective"),
      labels = c("Risk", "Protective")
    ) +
    geom_hline(yintercept = fdr_thresh, linetype = "dashed", color = "black", linewidth = 0.5) +
    annotate("text", x = x_max * 0.95, y = fdr_thresh, label = paste0("P = ", format(fdr_threshold_p, digits = 2, scientific = TRUE)), 
             hjust = 1, vjust = -0.5, size = 2.5, color = "black") +
    geom_vline(xintercept = 0, linetype = "solid", color = "grey50", linewidth = 0.3) +
    geom_text_repel(data = top10, aes(label = feature), size = 2.5, max.overlaps = 20,
                    segment.size = 0.2, segment.alpha = 0.5, min.segment.length = 0, show.legend = FALSE) +
    labs(title = display_name, subtitle = subtitle_text, caption = caption_text,
         x = effect_label, y = expression(-log[10](P))) +
    theme_bw(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 12),
      plot.subtitle = element_text(size = 9, color = "grey40"),
      plot.caption = element_text(size = 8, color = "grey50", hjust = 0),
      panel.grid.minor = element_blank(),
      legend.position = "right",
      legend.box = "vertical"
    ) +
    coord_cartesian(xlim = c(-x_max, x_max), ylim = c(0, y_max))
  
  return(list(plot = p, truncated = data.frame(), n_total = n_total, n_sig = n_sig))
}

# Function for PROTEOMICS volcano plot (publication quality)
create_volcano_prot <- function(data, effect_col, trait_name, effect_type = "Beta") {
  df <- data.frame(
    feature = data$feature,
    effect = data[[effect_col]],
    neg_log10_p = data$neg_log10_p,
    stringsAsFactors = FALSE
  )
  
  if (effect_type == "HR") {
    df$effect <- log(df$effect)
    effect_label <- expression(log(HR)~"per 1 SD increase")
  } else {
    effect_label <- expression(beta~"per 1 SD increase")
  }
  
  df <- df[is.finite(df$effect) & is.finite(df$neg_log10_p), ]
  
  # Cap values at limits
  effect_cap <- 2    # Cap values at ±2
  p_cap <- 300       # Cap values at 300
  
  # Cap values for plotting
  df$effect_plot <- pmax(pmin(df$effect, effect_cap), -effect_cap)
  df$p_plot <- pmin(df$neg_log10_p, p_cap)
  
  # FDR correction for significance (consistent with Tier 2)
  df$pvalue <- 10^(-df$neg_log10_p)
  df$fdr <- p.adjust(df$pvalue, method = "fdr")
  df$fdr_sig <- df$fdr < 0.05
  
  # Find approximate threshold for FDR < 0.05 (for reference line)
  fdr_threshold_p <- max(df$pvalue[df$fdr_sig], na.rm = TRUE)
  fdr_thresh <- -log10(fdr_threshold_p)
  if (!is.finite(fdr_thresh)) fdr_thresh <- -log10(0.05)
  
  # Count significant
  n_total <- nrow(df)
  n_sig <- sum(df$fdr_sig)
  
  # Create significance factor for legend
  df$sig_label <- factor(
    case_when(
      df$fdr_sig & df$effect > 0 ~ "Risk",
      df$fdr_sig & df$effect < 0 ~ "Protective",
      TRUE ~ "NS"
    ),
    levels = c("Risk", "Protective", "NS")
  )
  
  # Count truncated points (for both effect and p-value)
  n_effect_trunc <- sum(abs(df$effect) > effect_cap)
  n_p_trunc <- sum(df$neg_log10_p > p_cap)
  
  # Top 10 by p-value for annotation (using real p, not capped)
  top10 <- df %>% arrange(desc(neg_log10_p)) %>% head(10)
  
  # Axis limits
  x_max <- max(abs(df$effect_plot), na.rm = TRUE) * 1.05
  y_max <- max(df$p_plot, na.rm = TRUE) * 1.1
  
  # Title and subtitle
  display_name <- ifelse(trait_name %in% names(trait_names), trait_names[[trait_name]], trait_name)
  subtitle_text <- paste0("N = ", n_total, " ; BH-FDR < 0.05 = ", n_sig)
  
  # Build caption only if truncation occurred
  caption_parts <- c()
  if (n_effect_trunc > 0) {
    caption_parts <- c(caption_parts, paste0("Effect sizes truncated at \u00b1", effect_cap, " (", n_effect_trunc, " points)"))
  }
  if (n_p_trunc > 0) {
    caption_parts <- c(caption_parts, paste0("-log10(P) capped at ", p_cap, " (", n_p_trunc, " points)"))
  }
  caption_text <- if (length(caption_parts) > 0) paste(caption_parts, collapse = "; ") else NULL
  
  p <- ggplot(df, aes(x = effect_plot, y = p_plot, color = sig_label)) +
    geom_point(data = subset(df, sig_label == "NS"), alpha = 0.25, size = 0.8) +
    geom_point(data = subset(df, sig_label == "Protective"), alpha = 0.7, size = 1.2) +
    geom_point(data = subset(df, sig_label == "Risk"), alpha = 0.7, size = 1.2) +
    scale_color_manual(
      values = c("Risk" = RED, "Protective" = BLUE, "NS" = GRAY),
      name = "Association",
      breaks = c("Risk", "Protective"),
      labels = c("Risk", "Protective")
    ) +
    geom_hline(yintercept = fdr_thresh, linetype = "dashed", color = "black", linewidth = 0.5) +
    annotate("text", x = x_max * 0.95, y = fdr_thresh, label = paste0("P = ", format(fdr_threshold_p, digits = 2, scientific = TRUE)), 
             hjust = 1, vjust = -0.5, size = 2.5, color = "black") +
    geom_vline(xintercept = 0, linetype = "solid", color = "grey50", linewidth = 0.3) +
    geom_text_repel(data = top10, aes(label = feature), size = 2.5, max.overlaps = 20,
                    segment.size = 0.2, segment.alpha = 0.5, min.segment.length = 0, show.legend = FALSE) +
    labs(title = display_name, subtitle = subtitle_text, caption = caption_text,
         x = effect_label, y = expression(-log[10](P))) +
    theme_bw(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 12),
      plot.subtitle = element_text(size = 9, color = "grey40"),
      plot.caption = element_text(size = 8, color = "grey50", hjust = 0),
      panel.grid.minor = element_blank(),
      legend.position = "right",
      legend.box = "vertical"
    ) +
    coord_cartesian(xlim = c(-x_max, x_max), ylim = c(0, y_max))
  
  return(list(plot = p, n_total = n_total, n_sig = n_sig))
}

# Process METABOLOMICS
cat("Processing METABOLOMICS...\n")
files <- get_files("metabolomics")
metab_truncated <- list()

cox_plots <- list()
for (trait in names(files$cox)) {
  data <- read.csv(files$cox[[trait]])
  result <- create_volcano_metab(data, "hr", trait, effect_type = "HR")
  cox_plots[[trait]] <- result$plot
  # Save individual plot
  ggsave(paste0("volcano_plots/", tolower(trait), "_metabolomics.png"), result$plot, width = 6, height = 5, dpi = 600, create.dir = TRUE)
  if (nrow(result$truncated) > 0) {
    metab_truncated[[trait]] <- result$truncated$feature
    cat("  ", trait, "- Truncated:", nrow(result$truncated), "\n")
  }
}

lm_plots <- list()
for (trait in names(files$lm)) {
  data <- read.csv(files$lm[[trait]])
  result <- create_volcano_metab(data, "beta", trait, effect_type = "Beta")
  lm_plots[[trait]] <- result$plot
  # Save individual plot
  ggsave(paste0("volcano_plots/", tolower(trait), "_metabolomics.png"), result$plot, width = 6, height = 5, dpi = 600, create.dir = TRUE)
  if (nrow(result$truncated) > 0) {
    metab_truncated[[trait]] <- result$truncated$feature
    cat("  ", trait, "- Truncated:", nrow(result$truncated), "\n")
  }
}

# Save metabolomics plots
cox_combined <- wrap_plots(cox_plots, nrow = 1) + 
  plot_annotation(title = "Cox Models (Metabolomics)", subtitle = "Axes truncated for visualization",
                  theme = theme(plot.title = element_text(face = "bold", size = 14)))
ggsave("comprehensive_summary/volcano_cox_metabolomics.png", cox_combined, width = 14, height = 5, dpi = 600)

lm_combined <- wrap_plots(lm_plots, nrow = 2) + 
  plot_annotation(title = "Ridge Regression (Metabolomics)", subtitle = "Axes truncated at 99.5th percentile",
                  theme = theme(plot.title = element_text(face = "bold", size = 14)))
ggsave("comprehensive_summary/volcano_lm_metabolomics.png", lm_combined, width = 16, height = 9, dpi = 600)

all_plots <- c(cox_plots, lm_plots)
all_combined <- wrap_plots(all_plots, nrow = 2) + 
  plot_annotation(title = "Volcano Plots - Metabolomics (Winsorized)", subtitle = "Axes truncated for visualization",
                  theme = theme(plot.title = element_text(face = "bold", size = 16)))
ggsave("comprehensive_summary/volcano_all_metabolomics.png", all_combined, width = 20, height = 10, dpi = 600)

# Process PROTEOMICS (no truncation)
cat("\nProcessing PROTEOMICS (no truncation)...\n")
files <- get_files("proteomics")

cox_plots <- list()
for (trait in names(files$cox)) {
  data <- read.csv(files$cox[[trait]])
  result <- create_volcano_prot(data, "hr", trait, effect_type = "HR")
  cox_plots[[trait]] <- result$plot
  # Save individual plot
  ggsave(paste0("volcano_plots/", tolower(trait), "_proteomics.png"), result$plot, width = 6, height = 5, dpi = 600, create.dir = TRUE)
  cat("  ", trait, "done\n")
}

lm_plots <- list()
for (trait in names(files$lm)) {
  data <- read.csv(files$lm[[trait]])
  result <- create_volcano_prot(data, "beta", trait, effect_type = "Beta")
  lm_plots[[trait]] <- result$plot
  # Save individual plot
  ggsave(paste0("volcano_plots/", tolower(trait), "_proteomics.png"), result$plot, width = 6, height = 5, dpi = 600, create.dir = TRUE)
  cat("  ", trait, "done\n")
}

# Save proteomics plots
cox_combined <- wrap_plots(cox_plots, nrow = 1) + 
  plot_annotation(title = "Cox Models (Proteomics)", subtitle = "No truncation - all data shown",
                  theme = theme(plot.title = element_text(face = "bold", size = 14)))
ggsave("comprehensive_summary/volcano_cox_proteomics.png", cox_combined, width = 14, height = 5, dpi = 600)

lm_combined <- wrap_plots(lm_plots, nrow = 2) + 
  plot_annotation(title = "Ridge Regression (Proteomics)", subtitle = "No truncation - all data shown",
                  theme = theme(plot.title = element_text(face = "bold", size = 14)))
ggsave("comprehensive_summary/volcano_lm_proteomics.png", lm_combined, width = 16, height = 9, dpi = 600)

all_plots <- c(cox_plots, lm_plots)
all_combined <- wrap_plots(all_plots, nrow = 2) + 
  plot_annotation(title = "Volcano Plots - Proteomics (Winsorized)", subtitle = "No truncation - all data shown",
                  theme = theme(plot.title = element_text(face = "bold", size = 16)))
ggsave("comprehensive_summary/volcano_all_proteomics.png", all_combined, width = 20, height = 10, dpi = 600)

cat("\nDone! All plots saved.\n")

# Print truncated metabolites summary
cat("\n========== TRUNCATED METABOLITES ==========\n")
for (trait in names(metab_truncated)) {
  cat(trait, "(", length(metab_truncated[[trait]]), "):", paste(metab_truncated[[trait]], collapse = ", "), "\n\n")
}
