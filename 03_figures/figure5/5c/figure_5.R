# Figure 5C–D: SMR estimates and HEIDI results for CTSB and INHBC

library(ggplot2)
library(dplyr)



args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Supply the assembled tables and the directory of <trait>_pGWAS.tsv files.")
dest <- file.path(args[1], "figure5")
dir.create(dest, showWarnings = FALSE, recursive = TRUE)
pairs <- read.csv(file.path(args[1], "tiers.csv"), stringsAsFactors = FALSE)
selected <- subset(pairs, omic_type == "proteomics" &
    ((feature == "CTSB" & trait %in% c("eGFR", "T2DM", "LDL", "BMI")) |
     (feature == "INHBC" & trait %in% c("eGFR", "TG", "LDL", "HDL"))))
stopifnot(nrow(selected) == 8, !anyDuplicated(selected[c("feature", "trait")]))
# Read the effect and its SE at the same lead as the tier assignment.
data <- bind_rows(lapply(unique(selected$trait), function(tr) {
    raw <- read.delim(file.path(args[2], paste0(tr, "_pGWAS.tsv")),
                      na.strings = c("-", "NA", ""), stringsAsFactors = FALSE)
    raw <- raw %>%
        filter(SMR_Status == "SUCCESS") %>%
        select(Gene, Coloc_Lead_SNP, Chr, Pos, SMR_topSNP, SMR_b_SMR, SMR_se_SMR,
               SMR_p_SMR, SMR_p_HEIDI) %>%
        distinct()
    loci <- filter(selected, trait == tr)
    z <- inner_join(loci, raw, by = c(feature = "Gene", lead_snp = "Coloc_Lead_SNP",
                                      chrom = "Chr", pos = "Pos"))
    z <- mutate(z, across(c(SMR_b_SMR, SMR_se_SMR, SMR_p_SMR, SMR_p_HEIDI), as.numeric))
    stopifnot(nrow(z) == nrow(loci), all(z$SMR_se_SMR > 0),
              all(is.finite(z$SMR_b_SMR)), all(z$SMR_p_SMR > 0),
              all(abs(z$smr_p / z$SMR_p_SMR - 1) < 1e-8),
              all(abs(z$heidi_p / pmax(z$SMR_p_HEIDI, 1e-300) - 1) < 1e-8))
    transmute(z, protein = feature, trait, domain = ifelse(trait == "eGFR", "Kidney", "Metabolic"),
              lead_snp, instrument = SMR_topSNP, beta = SMR_b_SMR, se = SMR_se_SMR,
              smr_p, heidi_p, tier)
}))
stopifnot(!anyDuplicated(data[c("protein", "trait")]))
ctsb_data <- data[data$protein=="CTSB",]
inhbc_data <- data[data$protein=="INHBC",]
ctsb_data <- ctsb_data[match(c("eGFR","T2DM","LDL","BMI"),ctsb_data$trait),]
inhbc_data <- inhbc_data[match(c("eGFR","TG","LDL","HDL"),inhbc_data$trait),]
stopifnot(nrow(ctsb_data)==4,nrow(inhbc_data)==4,!anyNA(ctsb_data),!anyNA(inhbc_data))
# Domain colors
domain_colors <- c(
  "Kidney" = "#37AB78",
  "Metabolic" = "#589FF3",
  "Cardiovascular" = "#DC143C"
)

# ====================
# Forest plot
# ====================
create_forest_plot <- function(data, protein_name, xlim = NULL) {

  # Calculate derived variables
  data <- data %>%
    mutate(
      lower = beta - 1.96 * se,
      upper = beta + 1.96 * se,
      neg_log_p = -log10(smr_p),
      # HEIDI pass/fail
      heidi_pass = factor(ifelse(heidi_p > 0.01, "Pass", "Fail"), levels = c("Pass", "Fail")),
      # Domain as factor for proper ordering
      domain = factor(domain, levels = c("Kidney", "Cardiovascular", "Metabolic"))
    )

  # Preserve the order of outcomes in the original panels.
  data <- data %>%

    mutate(
      # Create ordered factor for y-axis - reversed for top-to-bottom display
      trait_ordered = factor(trait, levels = rev(trait))
    )

  # Get colors in the correct order for y-axis labels (reversed to match trait_ordered)
  y_axis_colors <- domain_colors[as.character(rev(data$domain))]

  # Calculate point sizes with better scaling (2 to 4 range - smaller)
  size_min <- 1.5
  size_max <- 2.85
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
  p_breaks <- if(protein_name=="CTSB") c(6,10) else c(20,30,40,60)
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
    scale_x_continuous(breaks = if(protein_name=="CTSB") seq(-.2,.1,.1) else seq(-.06,.06,.02),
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
p_ctsb <- create_forest_plot(ctsb_data, "CTSB", xlim = c(-0.25, 0.10))
p_inhbc <- create_forest_plot(inhbc_data, "INHBC", xlim = c(-0.06,0.06))

# ====================

for (key in c("Fig5C_CTSB","Fig5D_INHBC")){
 f <- file.path(dest, paste0(key, ".pdf"))
 if(capabilities("aqua"))quartz(type="pdf",file=f,width=4.8,height=2.62,bg="white") else cairo_pdf(file=f,width=4.8,height=2.62,bg="white")
 plot <- if (key == "Fig5C_CTSB") p_ctsb else p_inhbc
 print(plot)
 dev.off()
 ggsave(file.path(dest, paste0(key, ".png")), plot = plot, width = 4.8, height = 2.62,
        dpi = 600, bg = "white")
}

write.csv(bind_rows(ctsb_data, inhbc_data), file.path(dest, "figure5C_data.csv"), row.names = FALSE)
