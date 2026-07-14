# Figure 5C: Forest Plots for CTSB and INHBC
# Improved design with proper legends, better ordering, and publication-quality aesthetics

library(ggplot2)
library(dplyr)
library(cowplot)  # For combining legends

setwd("/path/to/data/ukb_analysis")

# ====================
# DATA
# ====================
ctsb_data <- data.frame(
  protein = "CTSB",
  trait = c("eGFR", "T2DM", "LDL", "BMI"),
  domain = c("Kidney", "Metabolic", "Metabolic", "Metabolic"),
  beta = c(-0.0138515, -0.184631, -0.0320126, -0.0104929),
  se = c(0.00198174, 0.0298656, 0.0065651, 0.00338824),
  smr_p = c(2.757734e-12, 6.326773e-10, 1.08158e-06, 0.001955851),
  heidi_p = c(0.01851639, 0.3607462, 0.795551, 0.0002115646),
  tier = c("Tier 1", "Tier 1", "Tier 1", "Tier 2"),
  stringsAsFactors = FALSE
)

inhbc_data <- data.frame(
  protein = "INHBC",
  trait = c("eGFR", "LDL", "TG", "HDL"),
  domain = c("Kidney", "Metabolic", "Metabolic", "Metabolic"),
  beta = c(-0.0230301, 0.0205957, 0.0366013, -0.0320342),
  se = c(0.00176738, 0.0024576, 0.00245918, 0.00467622),
  smr_p = c(8.187754e-39, 5.2739330e-17, 4.2147989e-50, 7.362015e-12),
  heidi_p = c(0.04847998, 0.01387834, 0.001459951, 1.157352e-08),
  tier = c("Tier 1", "Tier 1", "Tier 2", "Tier 2"),
  stringsAsFactors = FALSE
)

# Domain colors
domain_colors <- c(
  "Kidney" = "#37AB78",
  "Metabolic" = "#589FF3",
  "Cardiovascular" = "#DC143C"
)

# ====================
# HELPER FUNCTION - Improved version
# ====================
create_forest_plot <- function(data, protein_name, xlim = NULL) {

  # Calculate derived variables
  data <- data %>%
    mutate(
      lower = beta - 1.96 * se,
      upper = beta + 1.96 * se,
      neg_log_p = -log10(smr_p),
      # HEIDI pass/fail
      heidi_pass = factor(ifelse(heidi_p >= 0.01, "Pass", "Fail"), levels = c("Pass", "Fail")),
      # Domain as factor for proper ordering
      domain = factor(domain, levels = c("Kidney", "Cardiovascular", "Metabolic")),
      # Tier (kept for reference but not used for alpha anymore)
      tier_factor = factor(tier, levels = c("Tier 1", "Tier 2"))
    )

  # IMPROVED ORDERING: Group by domain, then sort by significance within domain
  data <- data %>%
    arrange(domain, desc(neg_log_p)) %>%
    mutate(
      # Create ordered factor for y-axis - reversed for top-to-bottom display
      trait_ordered = factor(trait, levels = rev(trait))
    )

  # Get colors in the correct order for y-axis labels (reversed to match trait_ordered)
  y_axis_colors <- domain_colors[as.character(rev(data$domain))]

  # Calculate point sizes with better scaling (2 to 4 range - smaller)
  size_min <- 2
  size_max <- 4
  p_range <- range(data$neg_log_p)
  data <- data %>%
    mutate(
      point_size = size_min + (neg_log_p - p_range[1]) / (p_range[2] - p_range[1]) * (size_max - size_min)
    )

  # Data-driven x-axis - use custom xlim if provided
  if (!is.null(xlim)) {
    x_min <- xlim[1]
    x_max <- xlim[2]
  } else {
    # ASYMMETRIC but always include 0 for reference line
    data_min <- min(data$lower)
    data_max <- max(data$upper)
    x_min <- min(0, data_min)
    x_max <- max(0, data_max)
    padding_left <- abs(data_min - x_min) * 0.1 + abs(data_min) * 0.1
    padding_right <- abs(data_max - x_max) * 0.1 + abs(data_max) * 0.1
    x_min <- x_min - padding_left - 0.01
    x_max <- x_max + padding_right + 0.01
  }

  # Create size legend data (for manual legend)
  p_breaks <- pretty(data$neg_log_p, n = 3)
  p_breaks <- p_breaks[p_breaks >= min(data$neg_log_p) & p_breaks <= max(data$neg_log_p)]
  if (length(p_breaks) < 2) p_breaks <- c(floor(min(data$neg_log_p)), ceiling(max(data$neg_log_p)))
  size_breaks <- size_min + (p_breaks - p_range[1]) / (p_range[2] - p_range[1]) * (size_max - size_min)

  # Create the main plot
  p <- ggplot(data, aes(x = beta, y = trait_ordered)) +
    # Light background strips for alternating traits (very light)
    annotate("rect",
             xmin = -Inf, xmax = Inf,
             ymin = seq(0.5, nrow(data) - 0.5, by = 2),
             ymax = seq(1.5, nrow(data) + 0.5, by = 2),
             fill = "grey98", alpha = 0.6) +
    # Reference line at 0
    geom_vline(xintercept = 0, color = "grey50", linetype = "dashed", linewidth = 0.5) +
    # CI bars - BLACK color (no alpha - same intensity for all)
    geom_errorbar(aes(xmin = lower, xmax = upper),
                  width = 0.3, linewidth = 0.6, color = "black", orientation = "y") +
    # Points - shape by HEIDI, color by domain, size by p-value (no alpha - same color for all)
    geom_point(aes(size = neg_log_p, shape = heidi_pass, fill = domain),
               color = "black", stroke = 0.5) +
    # Scales
    scale_shape_manual(name = "HEIDI",
                       values = c("Pass" = 21, "Fail" = 23)) +  # 21=circle, 23=diamond
    scale_fill_manual(name = "Trait domain",
                      values = domain_colors) +
    # Size scale with proper legend (map neg_log_p to size range)
    scale_size_continuous(
      name = expression(SMR~-log[10]*"("*italic(P)*")"),
      range = c(size_min, size_max),
      breaks = p_breaks,
      labels = round(p_breaks, 0),
      guide = guide_legend(order = 3, override.aes = list(shape = 21, fill = "grey50"))
    ) +
    scale_x_continuous(breaks = scales::pretty_breaks(n = 5),
                       limits = c(x_min, x_max)) +
    # Guides - arrange legend layout (HEIDI legend uses a solid color)
    guides(
      fill = guide_legend(order = 1, override.aes = list(size = 3, shape = 21)),
      shape = guide_legend(order = 2, override.aes = list(size = 3, fill = "grey50"))
    ) +
    # Theme - publication quality
    theme_classic(base_family = "Helvetica", base_size = 11) +
    theme(
      # Y-axis: black text (rely on domain legend for color coding)
      axis.text.y = element_text(size = 10, color = "grey20"),
      axis.text.x = element_text(size = 9, color = "grey30"),
      axis.title.x = element_text(size = 10, color = "grey20", margin = margin(t = 10)),
      axis.title.y = element_blank(),
      axis.line = element_line(color = "grey70", linewidth = 0.3),
      axis.ticks = element_line(color = "grey70", linewidth = 0.2),
      axis.ticks.y = element_blank(),
      # Legend - positioned at right, aligned
      legend.position = "right",
      legend.box = "vertical",
      legend.justification = "top",
      legend.box.just = "left",
      legend.margin = margin(l = 5),
      legend.title = element_text(size = 8, face = "bold", color = "grey30"),
      legend.text = element_text(size = 7, color = "grey40"),
      legend.key.size = unit(0.8, "lines"),
      legend.spacing.y = unit(0.3, "lines"),
      legend.box.spacing = unit(0.3, "lines"),
      # Panel - very light gridlines, no heavy borders
      panel.grid.major.x = element_line(color = "grey95", linewidth = 0.2),
      panel.border = element_blank(),
      # Margins
      plot.margin = margin(10, 10, 10, 10)
    ) +
    labs(
      x = expression("Effect size ("*beta*")")
    )

  return(p)
}

# ====================
# CREATE PLOTS
# ====================
p_ctsb <- create_forest_plot(ctsb_data, "CTSB", xlim = c(-0.25, 0.1))
p_inhbc <- create_forest_plot(inhbc_data, "INHBC")

# ====================
# SAVE - Improved dimensions for publication
# ====================
dir.create("figure5", showWarnings = FALSE)

# Dimensions: wider for legend, appropriate height for 4 traits
plot_width <- 6.5
plot_height <- 3.5

# Save CTSB
ggsave("figure5/figure5C_CTSB.pdf", plot = p_ctsb,
       width = plot_width, height = plot_height)
ggsave("figure5/figure5C_CTSB.png", plot = p_ctsb,
       width = plot_width, height = plot_height, dpi = 600)

# Save INHBC
ggsave("figure5/figure5C_INHBC.pdf", plot = p_inhbc,
       width = plot_width, height = plot_height)
ggsave("figure5/figure5C_INHBC.png", plot = p_inhbc,
       width = plot_width, height = plot_height, dpi = 600)

# Save combined data
write.csv(bind_rows(ctsb_data, inhbc_data), "figure5/figure5C_data.csv", row.names = FALSE)

cat("Saved:\n")
cat("  - figure5/figure5C_CTSB.pdf/png\n")
cat("  - figure5/figure5C_INHBC.pdf/png\n")
cat("  - figure5/figure5C_data.csv\n")
