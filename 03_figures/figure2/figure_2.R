# Miami Plot - Stacked with NO GAP, Independent Scales
# Each omic type has its OWN scale (exactly like original volcano plots)
# But visually combined without separation

library(ggplot2)
library(dplyr)
library(patchwork)
library(ggrepel)

# Color palette - Tier 1 unmistakable, Others fade into background
TIER1_COLOR <- "#E31A1C"  # Bright red - Tier 1 (SMR + HEIDI)
GOLD_COLOR <- "#FFB300"  # Gold - Tier 1 with literature evidence
CTSB_COLOR <- "#00BFC4"  # Cyan/Teal - CTSB (cross-trait pleiotropic hub)
GRAY <- "#A0A0A0"  # Gray for metabolomics
GRAY_PROT <- "#E8E8E8"  # Very light gray for proteomics - fades into background

# The authors manually selected proteins for each trait.
# Gold marks selected Tier 1 associations with literature evidence.
HIGH_CONF_PROTEINS <- list(
  TG = c("ANGPTL3", "PLTP"),
  T2DM = c("TSPAN8", "PAM"),
  Kidney = c("CTSB", "INHBC"),
  eGFR_Slope = c("PGF", "INHBC"),
  CAD = c("PCSK9"),
  SBP = c("OGN"),
  DBP = c("NCAN"),
  LDL = c("ANGPTL3", "INHBC"),
  HDL = c("LCAT", "GALNT2"),
  BMI = c("VGF")
)

# Cross-trait pleiotropic hub (special highlight)
CTSB_PROTEIN <- "CTSB"

# Default x-axis limits
EFFECT_CAP <- 0.5  # Default for most traits
EFFECT_CAP_KIDNEY_EGFR_PROT <- 0.20  # For Kidney and eGFR proteomics
EFFECT_CAP_EGFR_META <- 0.23  # For eGFR metabolomics
EFFECT_CAP_KIDNEY_META <- 0.20  # For Kidney metabolomics
EFFECT_CAP_BP <- 1.0  # Wider scale for SBP/DBP (volcano plot style)

setwd("/path/to/data/ukb_analysis")
tier3 <- read.csv("comprehensive_summary/tier3_heidi_pass.csv")

get_files <- function(omic_type) {
  suffix <- ifelse(omic_type == "metabolomics", "metabolomics", "proteomics")
  list(
    cox = list(
      Kidney = paste0("association_study_v0129/kidney_cox_", suffix, "_results.csv"),
      CAD = paste0("association_study_v0129/cad_cox_", suffix, "_results.csv"),
      T2DM = paste0("association_study_v0129/t2dm_cox_", suffix, "_results.csv")
    ),
    lm = list(
      BMI = paste0("association_study_v0129/bmi_lm_", suffix, "_results.csv"),
      LDL = paste0("association_study_v0129/ldl_adjusted_lm_", suffix, "_results.csv"),
      HDL = paste0("association_study_v0129/hdl_lm_", suffix, "_results.csv"),
      TG = paste0("association_study_v0129/tg_lm_", suffix, "_results.csv"),
      SBP = paste0("association_study_v0129/sbp_adjusted_lm_", suffix, "_results.csv"),
      DBP = paste0("association_study_v0129/dbp_adjusted_lm_", suffix, "_results.csv"),
      eGFR_Slope = paste0("association_study_v0129/egfr_slope_lm_", suffix, "_results.csv")
    )
  )
}

trait_names <- list(
  "Kidney" = "Kidney Event", "CAD" = "Coronary Artery Disease", "T2DM" = "Type 2 Diabetes",
  "BMI" = "Body Mass Index", "LDL" = "LDL Cholesterol", "HDL" = "HDL Cholesterol",
  "TG" = "Triglycerides", "SBP" = "Systolic BP", "DBP" = "Diastolic BP",
  "eGFR_Slope" = "eGFR Slope"
)

# PROTEOMICS panel - Nature publication style with FDR threshold line
create_prot_panel <- function(data, effect_col, trait_name, effect_type, tier3_features, x_cap = EFFECT_CAP, p_cap = 300) {
  df <- data.frame(
    feature = data$feature,
    effect = data[[effect_col]],
    neg_log10_p = data$neg_log10_p,
    stringsAsFactors = FALSE
  )
  if (effect_type == "HR") df$effect <- log(df$effect)
  df <- df[is.finite(df$effect) & is.finite(df$neg_log10_p), ]

  # Cap p-value and winsorize effect size
  df$effect_plot <- pmax(pmin(df$effect, x_cap), -x_cap)  # Winsorize effect size
  x_max <- x_cap
  df$p_plot <- pmin(df$neg_log10_p, p_cap)
  df$pvalue <- 10^(-df$neg_log10_p)
  df$fdr <- p.adjust(df$pvalue, method = "fdr")
  df$fdr_sig <- df$fdr < 0.05
  df$is_tier3 <- df$fdr_sig & toupper(df$feature) %in% toupper(tier3_features)

  # Get high-confidence proteins for this trait
  high_conf <- if (!is.null(HIGH_CONF_PROTEINS[[trait_name]])) toupper(HIGH_CONF_PROTEINS[[trait_name]]) else character(0)

  # Categorize: CTSB (special), High-Confidence (gold), Tier 1 (red), Other (gray)
  df$highlight <- case_when(
    toupper(df$feature) == CTSB_PROTEIN & df$is_tier3 ~ "CTSB",
    toupper(df$feature) %in% high_conf & df$is_tier3 ~ "High-Confidence",
    df$is_tier3 ~ "Tier 1",
    TRUE ~ "Other"
  )

  # Calculate FDR threshold
  if (any(df$fdr_sig)) {
    fdr_threshold_p <- max(df$pvalue[df$fdr_sig], na.rm = TRUE)
    fdr_thresh <- -log10(fdr_threshold_p)
  } else {
    fdr_thresh <- -log10(0.05)
  }
  fdr_thresh <- min(fdr_thresh, p_cap)

  n_total <- nrow(df)
  n_tier3 <- sum(df$is_tier3)
  # Convert protein names to uppercase for labels
  label_df <- df %>% filter(is_tier3) %>% arrange(desc(neg_log10_p)) %>% head(15)
  label_df$feature <- toupper(label_df$feature)

  # Y-axis: data-driven with cap
  y_max <- min(max(df$p_plot, na.rm = TRUE) * 1.05, p_cap)

  # Separate CTSB for special annotation
  ctsb_df <- df %>% filter(highlight == "CTSB")
  has_ctsb <- nrow(ctsb_df) > 0

  p <- ggplot(df, aes(x = effect_plot, y = p_plot)) +
    # Other points: small, faded, in background (lighter gray for proteomics)
    geom_point(data = subset(df, highlight == "Other"), color = GRAY_PROT, alpha = 0.2, size = 0.6) +
    # Tier 1 points (standard): red with subtle outline
    geom_point(data = subset(df, highlight == "Tier 1"), fill = TIER1_COLOR, color = "grey50",
               size = 1.8, shape = 21, stroke = 0.25) +
    # High-Confidence points: gold with darker outline (slightly larger than red)
    geom_point(data = subset(df, highlight == "High-Confidence"), fill = GOLD_COLOR, color = "grey30",
               size = 2.0, shape = 21, stroke = 0.3) +
    # CTSB: special cyan/teal color, slightly larger, bold outline
    geom_point(data = subset(df, highlight == "CTSB"), fill = CTSB_COLOR, color = "black",
               size = 2.1, shape = 21, stroke = 0.4) +
    geom_hline(yintercept = fdr_thresh, linetype = "dashed", color = "black", linewidth = 0.4) +
    geom_vline(xintercept = 0, linetype = "solid", color = "grey40", linewidth = 0.4) +
    geom_text_repel(data = label_df, aes(label = feature), size = 4.5, max.overlaps = 50,
                    segment.size = 0.2, segment.color = "grey50", show.legend = FALSE,
                    color = "black", fontface = "italic",
                    box.padding = 0.4, point.padding = 0.3, force = 2,
                    min.segment.length = 0.2) +
    # Special annotation arrow for CTSB if present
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

# METABOLOMICS panel - Nature publication style, with special Kidney/CAD handling and FDR threshold
create_meta_panel <- function(data, effect_col, trait_name, effect_type, tier3_features, x_cap = EFFECT_CAP) {
  df <- data.frame(
    feature = data$feature,
    effect = data[[effect_col]],
    neg_log10_p = data$neg_log10_p,
    stringsAsFactors = FALSE
  )
  if (effect_type == "HR") df$effect <- log(df$effect)
  df <- df[is.finite(df$effect) & is.finite(df$neg_log10_p), ]

  # Cap p-value and winsorize effect size
  p_cap <- 300
  df$effect_plot <- pmax(pmin(df$effect, x_cap), -x_cap)  # Winsorize effect size
  x_max <- x_cap
  df$p_plot <- pmin(df$neg_log10_p, p_cap)
  df$pvalue <- 10^(-df$neg_log10_p)
  df$fdr <- p.adjust(df$pvalue, method = "fdr")
  df$fdr_sig <- df$fdr < 0.05
  df$is_tier3 <- df$fdr_sig & df$feature %in% tier3_features
  df$highlight <- ifelse(df$is_tier3, "Tier 1", "Other")

  # Calculate FDR threshold
  if (any(df$fdr_sig)) {
    fdr_threshold_p <- max(df$pvalue[df$fdr_sig], na.rm = TRUE)
    fdr_thresh <- -log10(fdr_threshold_p)
  } else {
    fdr_thresh <- -log10(0.05)
  }
  fdr_thresh <- min(fdr_thresh, p_cap)

  n_total <- nrow(df)
  n_tier3 <- sum(df$is_tier3)
  # Only label top 7 Tier1 metabolites (reduced to avoid overlap)
  label_df <- df %>% filter(is_tier3) %>% arrange(desc(neg_log10_p)) %>% head(7)

  # Y-axis: data-driven with cap
  y_max <- min(max(df$p_plot, na.rm = TRUE) * 1.05, p_cap)

  # X-axis label: Effect Size only
  effect_label <- "Effect Size"


  p <- ggplot(df, aes(x = effect_plot, y = p_plot)) +
    # Other points: small, faded, in background
    geom_point(data = subset(df, highlight == "Other"), color = GRAY, alpha = 0.2, size = 0.6) +
    # Tier 1 points: smaller, with subtle outline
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
    labs(x = effect_label, y = expression(-log[10](italic(P)))) +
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

create_miami_plot <- function(trait_name, smr_trait = NULL) {
  cat("Processing", trait_name, "...\n")

  if (is.null(smr_trait)) {
    smr_trait <- case_when(
      trait_name == "eGFR_Slope" ~ "eGFR",
      trait_name == "Kidney" ~ "eGFR",
      TRUE ~ trait_name
    )
  }

  tier3_prot <- tier3 %>% filter(trait == smr_trait, omic_type == "proteomics") %>% pull(feature)
  tier3_meta <- tier3 %>% filter(trait == smr_trait, omic_type == "metabolomics") %>% pull(feature)

  prot_files <- get_files("proteomics")
  meta_files <- get_files("metabolomics")
  is_cox <- trait_name %in% names(prot_files$cox)

  if (is_cox) {
    prot_data <- read.csv(prot_files$cox[[trait_name]])
    meta_data <- read.csv(meta_files$cox[[trait_name]])
    effect_col <- "hr"
    effect_type <- "HR"
  } else {
    prot_data <- read.csv(prot_files$lm[[trait_name]])
    meta_data <- read.csv(meta_files$lm[[trait_name]])
    effect_col <- "beta"
    effect_type <- "Beta"
  }

  # X-axis: trait-specific limits
  if (trait_name %in% c("eGFR_Slope", "Kidney")) {
    prot_x_cap <- EFFECT_CAP_KIDNEY_EGFR_PROT  # 0.20
    meta_x_cap <- ifelse(trait_name == "eGFR_Slope", EFFECT_CAP_EGFR_META, EFFECT_CAP_KIDNEY_META)  # 0.23 for eGFR, 0.20 for Kidney
  } else if (trait_name %in% c("SBP", "DBP")) {
    # Data-driven: use actual range for volcano-plot style
    prot_range <- max(abs(prot_data[[effect_col]]), na.rm = TRUE) * 1.05
    meta_range <- max(abs(meta_data[[effect_col]]), na.rm = TRUE) * 1.05
    shared_range <- max(prot_range, meta_range)
    prot_x_cap <- shared_range
    meta_x_cap <- shared_range
  } else if (trait_name %in% c("BMI", "HDL", "TG")) {
    prot_x_cap <- max(EFFECT_CAP, 1.05 * abs(prot_data[[effect_col]]), na.rm = TRUE)
    meta_x_cap <- max(EFFECT_CAP, 1.05 * abs(meta_data[[effect_col]]), na.rm = TRUE)
  } else {
    prot_x_cap <- EFFECT_CAP  # 0.5
    meta_x_cap <- EFFECT_CAP  # 0.5
  }
  # P-value cap: 30 for CAD, 100 for eGFR_Slope proteomics, 300 for others
  prot_p_cap <- case_when(
    trait_name == "CAD" ~ 50,
    trait_name == "eGFR_Slope" ~ 100,
    TRUE ~ 300
  )
  prot_result <- create_prot_panel(prot_data, effect_col, trait_name, effect_type, tier3_prot, prot_x_cap, prot_p_cap)
  meta_result <- create_meta_panel(meta_data, effect_col, trait_name, effect_type, tier3_meta, meta_x_cap)

  display_name <- ifelse(trait_name %in% names(trait_names), trait_names[[trait_name]], trait_name)

  # Determine direction labels based on trait type
  is_risk_trait <- trait_name %in% c("Kidney", "CAD", "T2DM")
  if (is_risk_trait) {
    left_label <- "Lower Risk"
    right_label <- "Higher Risk"
  } else {
    left_label <- "Lower"
    right_label <- "Higher"
  }

  # Create separator with colored arrows and direction labels
  separator <- ggplot() +
    # Left side (blue - protective/lower) - slightly beyond border, thinner
    geom_segment(aes(x = -1.1, xend = 0, y = 0.5, yend = 0.5), color = "#2166AC", linewidth = 0.6,
                 arrow = arrow(length = unit(0.15, "cm"), type = "closed", ends = "first")) +
    # Right side (red - risk/higher) - slightly beyond border, thinner
    geom_segment(aes(x = 0, xend = 1.1, y = 0.5, yend = 0.5), color = "#B2182B", linewidth = 0.6,
                 arrow = arrow(length = unit(0.15, "cm"), type = "closed", ends = "last")) +
    # Direction labels (above the line)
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

# Generate
all_traits <- c("Kidney", "CAD", "T2DM", "BMI", "LDL", "HDL", "TG", "SBP", "DBP", "eGFR_Slope")
dir.create("miami_plots", showWarnings = FALSE)

for (trait in all_traits) {
  p <- create_miami_plot(trait)
  ggsave(paste0("miami_plots/miami_", tolower(gsub("_", "", trait)), ".png"), p, width = 6, height = 7, dpi = 600)
  cat("  Saved\n")
}

# Combined plot for all traits EXCEPT Kidney and eGFR_Slope
standard_traits <- c("CAD", "T2DM", "BMI", "LDL", "HDL", "TG", "SBP", "DBP")
cat("\nGenerating combined plot for standard traits...\n")
standard_plots <- lapply(standard_traits, create_miami_plot)
combined_standard <- wrap_plots(standard_plots, ncol = 4) +
  plot_annotation(title = "Miami Plots - All Traits",
                  theme = theme(plot.title = element_text(face = "bold", size = 14, hjust = 0.5)))
ggsave("miami_plots/miami_combined_all_standard.png", combined_standard, width = 20, height = 14, dpi = 600)
cat("Combined standard traits plot saved!\n")

# Key traits combined plot
key_traits <- c("LDL", "HDL", "TG", "T2DM", "eGFR_Slope", "CAD")
key_plots <- lapply(key_traits, create_miami_plot)
combined <- wrap_plots(key_plots, ncol = 3) +
  plot_annotation(title = "Miami Plots", subtitle = "Red = Tier 1 (SMR+HEIDI)",
                  theme = theme(plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
                                plot.subtitle = element_text(size = 11, hjust = 0.5)))
ggsave("miami_plots/miami_combined_key_traits.png", combined, width = 16, height = 14, dpi = 600)

# Create standalone legend figure with clear descriptions
legend_plot <- ggplot() +
  # CTSB - Cross-trait pleiotropic hub (cyan/teal)
  geom_point(aes(x = 1, y = 3), fill = CTSB_COLOR, color = "black", size = 4, shape = 21, stroke = 0.6) +
  annotate("text", x = 1.35, y = 3, label = "Multi-trait protein (CTSB)",
           hjust = 0, size = 3.2, color = "black") +
  # High-Confidence - Gold (Tier 1 with literature evidence)
  geom_point(aes(x = 1, y = 2.5), fill = GOLD_COLOR, color = "grey30", size = 3.5, shape = 21, stroke = 0.4) +
  annotate("text", x = 1.35, y = 2.5, label = "Tier 1 with literature evidence",
           hjust = 0, size = 3.2, color = "black") +
  # Tier 1 - Red (SMR + HEIDI)
  geom_point(aes(x = 1, y = 2), fill = TIER1_COLOR, color = "grey50", size = 3.2, shape = 21, stroke = 0.25) +
  annotate("text", x = 1.35, y = 2, label = "Tier 1 with endpoint q < 0.05",
           hjust = 0, size = 3.2, color = "black") +
  # Gray dot - Other (faded)
  geom_point(aes(x = 1, y = 1.5), color = GRAY, size = 2.5, alpha = 0.4) +
  annotate("text", x = 1.35, y = 1.5, label = "Other associations",
           hjust = 0, size = 3.2, color = "black") +
  # Dashed line - FDR threshold
  geom_segment(aes(x = 0.82, xend = 1.18, y = 1, yend = 1), linetype = "dashed",
               color = "black", linewidth = 0.5) +
  annotate("text", x = 1.35, y = 1, label = "FDR-corrected significance threshold (q < 0.05)",
           hjust = 0, size = 3.2, color = "black") +
  coord_cartesian(xlim = c(0.5, 5.5), ylim = c(0.5, 3.5)) +
  theme_void() +
  theme(plot.margin = margin(10, 10, 10, 10))

ggsave("miami_plots/miami_legend.png", legend_plot, width = 5, height = 2, dpi = 600)
cat("Legend saved!\n")

cat("\nDone!\n")
