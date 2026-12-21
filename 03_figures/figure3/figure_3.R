# Miami Plots for eGFR (baseline) and UACR regression results
# Replicates exact format from kidney event / eGFR slope Miami plots
# Same tier3 highlighting, same visual style

library(ggplot2)
library(dplyr)
library(patchwork)
library(ggrepel)

# --- Color palette (identical to miami_plots.R) ---
TIER1_COLOR <- "#E31A1C"
GOLD_COLOR <- "#FFB300"
CTSB_COLOR <- "#00BFC4"
GRAY <- "#A0A0A0"
GRAY_PROT <- "#E8E8E8"

# The authors manually selected proteins for each trait.
# Gold marks selected Tier 1 associations with literature evidence.
HIGH_CONF_PROTEINS <- list(
  eGFR = c("PGF", "INHBC"),    # Same as eGFR_Slope
  UACR = c("CTSB", "INHBC")   # Same as Kidney
)

CTSB_PROTEIN <- "CTSB"

setwd("/path/to/data/ukb_analysis")
tier3 <- read.csv("comprehensive_summary/tier3_heidi_pass.csv")

# Use eGFR SMR trait for tier3 lookup (same as kidney/eGFR slope)
tier3_prot <- tier3 %>% filter(trait == "eGFR", omic_type == "proteomics") %>% pull(feature)
tier3_meta <- tier3 %>% filter(trait == "eGFR", omic_type == "metabolomics") %>% pull(feature)

cat(sprintf("Tier3 proteins: %d | metabolites: %d\n", length(tier3_prot), length(tier3_meta)))

# --- Panel functions (exact copy from miami_plots.R) ---

create_prot_panel <- function(data, effect_col, trait_name, trait_label, tier3_features,
                               x_cap = 0.20, p_cap = 300) {
  df <- data.frame(
    feature = data$feature,
    effect = data[[effect_col]],
    neg_log10_p = data$neg_log10_p,
    stringsAsFactors = FALSE
  )
  df <- df[is.finite(df$effect) & is.finite(df$neg_log10_p), ]

  df$effect_plot <- pmax(pmin(df$effect, x_cap), -x_cap)
  x_max <- x_cap
  df$p_plot <- pmin(df$neg_log10_p, p_cap)
  df$is_tier3 <- toupper(df$feature) %in% toupper(tier3_features)

  high_conf <- if (!is.null(HIGH_CONF_PROTEINS[[trait_name]])) toupper(HIGH_CONF_PROTEINS[[trait_name]]) else character(0)

  df$highlight <- case_when(
    toupper(df$feature) == CTSB_PROTEIN & df$is_tier3 ~ "CTSB",
    toupper(df$feature) %in% high_conf & df$is_tier3 ~ "High-Confidence",
    df$is_tier3 ~ "Tier 1",
    TRUE ~ "Other"
  )

  # FDR threshold
  df$pvalue <- 10^(-df$neg_log10_p)
  df$fdr <- p.adjust(df$pvalue, method = "fdr")
  df$fdr_sig <- df$fdr < 0.05
  if (any(df$fdr_sig)) {
    fdr_threshold_p <- max(df$pvalue[df$fdr_sig], na.rm = TRUE)
    fdr_thresh <- -log10(fdr_threshold_p)
  } else {
    fdr_thresh <- -log10(0.05)
  }
  fdr_thresh <- min(fdr_thresh, p_cap)

  n_total <- nrow(df)
  n_tier3 <- sum(df$is_tier3)
  label_df <- df %>% filter(is_tier3) %>% arrange(desc(neg_log10_p)) %>% head(15)
  label_df$feature <- toupper(label_df$feature)

  y_max <- min(max(df$p_plot, na.rm = TRUE) * 1.05, p_cap)

  ctsb_df <- df %>% filter(highlight == "CTSB")
  has_ctsb <- nrow(ctsb_df) > 0

  p <- ggplot(df, aes(x = effect_plot, y = p_plot)) +
    geom_point(data = subset(df, highlight == "Other"), color = GRAY_PROT, alpha = 0.2, size = 0.6) +
    geom_point(data = subset(df, highlight == "Tier 1"), fill = TIER1_COLOR, color = "grey50",
               size = 1.8, shape = 21, stroke = 0.25) +
    geom_point(data = subset(df, highlight == "High-Confidence"), fill = GOLD_COLOR, color = "grey30",
               size = 2.0, shape = 21, stroke = 0.3) +
    geom_point(data = subset(df, highlight == "CTSB"), fill = CTSB_COLOR, color = "black",
               size = 2.1, shape = 21, stroke = 0.4) +
    geom_hline(yintercept = fdr_thresh, linetype = "dashed", color = "black", linewidth = 0.4) +
    geom_vline(xintercept = 0, linetype = "solid", color = "grey40", linewidth = 0.4) +
    geom_text_repel(data = label_df, aes(label = feature), size = 4.5, max.overlaps = 50,
                    segment.size = 0.2, segment.color = "grey50", show.legend = FALSE,
                    color = "black", fontface = "italic",
                    box.padding = 0.4, point.padding = 0.3, force = 2,
                    min.segment.length = 0.2) +
    {if (has_ctsb) geom_segment(data = ctsb_df, aes(x = effect_plot + 0.03, xend = effect_plot + 0.01,
                                                      y = p_plot + y_max * 0.08, yend = p_plot + y_max * 0.02),
                                 arrow = arrow(length = unit(0.1, "cm"), type = "closed"),
                                 color = "black", linewidth = 0.5)} +
    scale_x_continuous(position = "top") +
    labs(x = NULL, y = expression(-log[10](italic(P)))) +
    theme_classic(base_size = 14) +
    theme(
      axis.title.x.top = element_text(size = 14, color = "black"),
      axis.text.x.top = element_text(size = 13, color = "black"),
      axis.ticks.x.top = element_line(color = "black", linewidth = 0.4),
      axis.line.x.top = element_line(color = "black", linewidth = 0.4),
      plot.margin = margin(5, 10, 0, 10),
      panel.grid = element_blank(),
      axis.line.y = element_line(color = "black", linewidth = 0.4),
      axis.ticks.y = element_line(color = "black", linewidth = 0.4),
      axis.text.y = element_text(size = 13, color = "black"),
      axis.title.y = element_text(size = 14, color = "black")
    ) +
    coord_cartesian(xlim = c(-x_max, x_max), ylim = c(0, y_max))

  return(list(plot = p, x_max = x_max, n_total = n_total, n_tier3 = n_tier3))
}

create_meta_panel <- function(data, effect_col, trait_name, trait_label, tier3_features,
                               x_cap = 0.20) {
  df <- data.frame(
    feature = data$feature,
    effect = data[[effect_col]],
    neg_log10_p = data$neg_log10_p,
    stringsAsFactors = FALSE
  )
  df <- df[is.finite(df$effect) & is.finite(df$neg_log10_p), ]

  p_cap <- 300
  df$effect_plot <- pmax(pmin(df$effect, x_cap), -x_cap)
  x_max <- x_cap
  df$p_plot <- pmin(df$neg_log10_p, p_cap)
  df$is_tier3 <- df$feature %in% tier3_features
  df$highlight <- ifelse(df$is_tier3, "Tier 1", "Other")

  # FDR threshold
  df$pvalue <- 10^(-df$neg_log10_p)
  df$fdr <- p.adjust(df$pvalue, method = "fdr")
  df$fdr_sig <- df$fdr < 0.05
  if (any(df$fdr_sig)) {
    fdr_threshold_p <- max(df$pvalue[df$fdr_sig], na.rm = TRUE)
    fdr_thresh <- -log10(fdr_threshold_p)
  } else {
    fdr_thresh <- -log10(0.05)
  }
  fdr_thresh <- min(fdr_thresh, p_cap)

  n_total <- nrow(df)
  n_tier3 <- sum(df$is_tier3)
  label_df <- df %>% filter(is_tier3) %>% arrange(desc(neg_log10_p)) %>% head(7)

  y_max <- min(max(df$p_plot, na.rm = TRUE) * 1.05, p_cap)

  p <- ggplot(df, aes(x = effect_plot, y = p_plot)) +
    geom_point(data = subset(df, highlight == "Other"), color = GRAY, alpha = 0.2, size = 0.6) +
    geom_point(data = subset(df, highlight == "Tier 1"), fill = TIER1_COLOR, color = "grey50",
               size = 1.8, shape = 21, stroke = 0.25) +
    geom_hline(yintercept = fdr_thresh, linetype = "dashed", color = "black", linewidth = 0.4) +
    geom_vline(xintercept = 0, linetype = "solid", color = "grey40", linewidth = 0.4) +
    geom_text_repel(data = label_df, aes(label = feature), size = 4.5, max.overlaps = 20,
                    segment.size = 0.3, segment.color = "grey50", show.legend = FALSE,
                    color = "black", fontface = "italic",
                    box.padding = 0.6, point.padding = 0.6, force = 5,
                    min.segment.length = 0, direction = "both",
                    seed = 42, nudge_y = 0) +
    labs(x = "Effect Size", y = expression(-log[10](italic(P)))) +
    theme_classic(base_size = 14) +
    theme(
      plot.margin = margin(0, 10, 5, 10),
      panel.grid = element_blank(),
      axis.line = element_line(color = "black", linewidth = 0.4),
      axis.ticks = element_line(color = "black", linewidth = 0.4),
      axis.text = element_text(size = 13, color = "black"),
      axis.title = element_text(size = 14, color = "black")
    ) +
    scale_y_reverse() +
    coord_cartesian(xlim = c(-x_max, x_max), ylim = c(y_max, 0))

  return(list(plot = p, n_total = n_total, n_tier3 = n_tier3))
}

# --- Create Miami plot function ---
create_kidney_miami <- function(trait_name, display_name, prot_file, meta_file,
                                 prot_x_cap = NULL, meta_x_cap = NULL, prot_p_cap = 100) {
  cat("Processing", display_name, "...\n")

  prot_data <- read.csv(prot_file)
  meta_data <- read.csv(meta_file)

  cat(sprintf("  Proteomics: %d features | Metabolomics: %d features\n",
              nrow(prot_data), nrow(meta_data)))

  # Data-driven x-axis: use actual range for volcano-plot style
  if (is.null(prot_x_cap) || is.null(meta_x_cap)) {
    prot_range <- max(abs(prot_data$beta), na.rm = TRUE) * 1.05
    meta_range <- max(abs(meta_data$beta), na.rm = TRUE) * 1.05
    shared_range <- max(prot_range, meta_range)
    if (is.null(prot_x_cap)) prot_x_cap <- shared_range
    if (is.null(meta_x_cap)) meta_x_cap <- shared_range
    cat(sprintf("  Data-driven x-axis: ±%.2f\n", shared_range))
  }

  prot_result <- create_prot_panel(prot_data, "beta", trait_name, display_name,
                                    tier3_prot, prot_x_cap, prot_p_cap)
  meta_result <- create_meta_panel(meta_data, "beta", trait_name, display_name,
                                    tier3_meta, meta_x_cap)

  cat(sprintf("  Prot: %d total (%d tier3) | Meta: %d total (%d tier3)\n",
              prot_result$n_total, prot_result$n_tier3,
              meta_result$n_total, meta_result$n_tier3))

  # Direction labels
  left_label <- "Lower"
  right_label <- "Higher"

  separator <- ggplot() +
    geom_segment(aes(x = -1.1, xend = 0, y = 0.5, yend = 0.5), color = "#2166AC", linewidth = 0.6,
                 arrow = arrow(length = unit(0.15, "cm"), type = "closed", ends = "first")) +
    geom_segment(aes(x = 0, xend = 1.1, y = 0.5, yend = 0.5), color = "#B2182B", linewidth = 0.6,
                 arrow = arrow(length = unit(0.15, "cm"), type = "closed", ends = "last")) +
    annotate("text", x = -0.5, y = 0.8, label = left_label, color = "#2166AC", size = 4.2, fontface = "bold") +
    annotate("text", x = 0.5, y = 0.8, label = right_label, color = "#B2182B", size = 4.2, fontface = "bold") +
    coord_cartesian(xlim = c(-1, 1), ylim = c(0, 1), clip = "off") +
    theme_void() +
    theme(plot.margin = margin(-5, 5, -5, 5))

  combined <- prot_result$plot / separator / meta_result$plot +
    plot_layout(heights = c(1, 0.08, 1)) +
    plot_annotation(
      title = display_name,
      theme = theme(
        plot.title = element_text(face = "bold", size = 16, hjust = 0.5, color = "black",
                                  margin = margin(b = 5))
      )
    )

  return(combined)
}

# ============================================================================
# GENERATE MIAMI PLOTS
# ============================================================================

RES_DIR <- "kidney_regression_results"
OUT_DIR <- "miami_plots"
dir.create(OUT_DIR, showWarnings = FALSE)

# --- eGFR ---
p_egfr <- create_kidney_miami(
  trait_name = "eGFR",
  display_name = "Baseline eGFR",
  prot_file = file.path(RES_DIR, "egfr_proteomics_results.csv"),
  meta_file = file.path(RES_DIR, "egfr_metabolomics_results.csv"),
  prot_p_cap = 100
)
ggsave(file.path(OUT_DIR, "miami_egfr_baseline.png"), p_egfr, width = 6, height = 7, dpi = 600)
cat("  Saved: miami_egfr_baseline.png\n")

# --- UACR ---
p_uacr <- create_kidney_miami(
  trait_name = "UACR",
  display_name = "UACR",
  prot_file = file.path(RES_DIR, "uacr_proteomics_results.csv"),
  meta_file = file.path(RES_DIR, "uacr_metabolomics_results.csv"),
  prot_p_cap = 100
)
ggsave(file.path(OUT_DIR, "miami_uacr.png"), p_uacr, width = 6, height = 7, dpi = 600)
cat("  Saved: miami_uacr.png\n")

# --- Combined side-by-side ---
combined <- p_egfr | p_uacr
ggsave(file.path(OUT_DIR, "miami_egfr_uacr_combined.png"), combined, width = 12, height = 7, dpi = 600)
cat("  Saved: miami_egfr_uacr_combined.png\n")

cat("\nDone!\n")
