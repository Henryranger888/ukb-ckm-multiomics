# Forest Plot for Multi-Trait Tier 1 Proteins
# Nature-quality publication figure

library(ggplot2)
library(dplyr)
library(ggtext)

setwd("/path/to/data/ukb_analysis")

# Nature-style color palette (muted, colorblind-friendly)
group_colors <- c(
  "Kidney" = "#2E7D32",
  "Cardiovascular" = "#C62828",
  "Metabolic" = "#1565C0"
)

trait_to_group <- c(
  "eGFR" = "Kidney",
  "CAD" = "Cardiovascular", "SBP" = "Cardiovascular", "DBP" = "Cardiovascular",
  "LDL" = "Metabolic", "HDL" = "Metabolic", "TG" = "Metabolic",
  "BMI" = "Metabolic", "T2DM" = "Metabolic"
)

# Short trait abbreviations
trait_labels <- c(
  "eGFR" = "eGFR", "CAD" = "CAD", "SBP" = "SBP", "DBP" = "DBP",
  "LDL" = "LDL", "HDL" = "HDL", "TG" = "TG", "BMI" = "BMI", "T2DM" = "T2DM"
)

tier3 <- read.csv("comprehensive_summary/tier3_heidi_pass.csv")
prot <- tier3 %>% filter(omic_type == "proteomics")
multi_trait_proteins <- prot %>%
  group_by(feature) %>% summarize(n_traits = n_distinct(trait)) %>%
  filter(n_traits > 1) %>% arrange(desc(n_traits)) %>% pull(feature)

smr_files <- list(
  "BMI" = "check_smr/BMI_pGWAS.tsv", "CAD" = "check_smr/CAD_pGWAS.tsv",
  "DBP" = "check_smr/DBP_pGWAS.tsv", "eGFR" = "check_smr/eGFR_pGWAS.tsv",
  "HDL" = "check_smr/HDL_pGWAS.tsv", "LDL" = "check_smr/LDL_pGWAS.tsv",
  "SBP" = "check_smr/SBP_pGWAS.tsv", "T2DM" = "check_smr/T2DM_pGWAS.tsv",
  "TG" = "check_smr/TG_pGWAS.tsv"
)

all_smr <- data.frame()
for (trait in names(smr_files)) {
  file_path <- smr_files[[trait]]
  if (file.exists(file_path)) {
    smr_data <- read.delim(file_path)
    tier3_proteins <- tier3 %>% filter(omic_type == "proteomics", trait == !!trait) %>% pull(feature)
    matching <- smr_data %>% filter(Gene %in% multi_trait_proteins & Gene %in% tier3_proteins)
    if (nrow(matching) > 0) { matching$trait <- trait; all_smr <- bind_rows(all_smr, matching) }
  }
}

all_smr <- all_smr %>%
  mutate(
    protein = Gene,
    beta = SMR_b_SMR,
    se = SMR_se_SMR,
    p_smr = SMR_p_SMR,
    p_heidi = SMR_p_HEIDI,
    beta_lower = beta - 1.96 * se,
    beta_upper = beta + 1.96 * se,
    group = trait_to_group[trait],
    neg_log10_p = -log10(p_smr),
    neglogp_cap = pmin(neg_log10_p, 50),
    ci_truncated_left = beta_lower < -1,
    ci_truncated_right = beta_upper > 1,
    beta_plot = pmax(pmin(beta, 1), -1),
    beta_lower_plot = pmax(pmin(beta_lower, 1), -1),
    beta_upper_plot = pmax(pmin(beta_upper, 1), -1),
    heidi_pass = p_heidi >= 0.01
  )

# Remove HEIDI-fail HDL entries for CD300LG
all_smr <- all_smr %>%
  filter(!(protein == "CD300LG" & trait == "HDL" & !heidi_pass))

protein_order <- prot %>%
  filter(feature %in% multi_trait_proteins) %>%
  group_by(feature) %>% summarize(n_traits = n_distinct(trait)) %>%
  arrange(desc(n_traits), feature) %>% pull(feature)

dir.create("forest_plots", showWarnings = FALSE)
trait_order <- c("eGFR", "CAD", "SBP", "DBP", "BMI", "T2DM", "LDL", "HDL", "TG")

# Build plot data with proper spacing
plot_data <- list()
y_pos <- 0
label_data <- list()
protein_blocks <- list()  # For alternating backgrounds

block_idx <- 0
for (i in seq_along(protein_order)) {
  prot_name <- protein_order[i]
  prot_data <- all_smr %>%
    filter(protein == prot_name) %>%
    mutate(trait = factor(trait, levels = trait_order)) %>%
    arrange(trait)

  if (nrow(prot_data) > 0) {
    block_idx <- block_idx + 1
    block_start <- y_pos + 1

    # Protein header row
    y_pos <- y_pos + 1
    label_data[[length(label_data) + 1]] <- data.frame(
      y_pos = y_pos,
      label = prot_name,
      is_header = TRUE,
      stringsAsFactors = FALSE
    )

    # Individual trait rows
    for (j in seq_len(nrow(prot_data))) {
      y_pos <- y_pos + 1
      trait_display <- trait_labels[as.character(prot_data$trait[j])]

      label_data[[length(label_data) + 1]] <- data.frame(
        y_pos = y_pos,
        label = trait_display,
        is_header = FALSE,
        stringsAsFactors = FALSE
      )

      plot_data[[length(plot_data) + 1]] <- data.frame(
        y_pos = y_pos,
        beta_plot = prot_data$beta_plot[j],
        beta_lower_plot = prot_data$beta_lower_plot[j],
        beta_upper_plot = prot_data$beta_upper_plot[j],
        group = prot_data$group[j],
        neglogp_cap = prot_data$neglogp_cap[j],
        heidi_pass = prot_data$heidi_pass[j],
        ci_truncated_left = prot_data$ci_truncated_left[j],
        ci_truncated_right = prot_data$ci_truncated_right[j],
        stringsAsFactors = FALSE
      )
    }

    block_end <- y_pos
    # Store block info for alternating stripes
    protein_blocks[[length(protein_blocks) + 1]] <- data.frame(
      ymin = block_start - 0.5,
      ymax = block_end + 0.5,
      odd = (block_idx %% 2 == 1)
    )
  }
}

labels_df <- bind_rows(label_data)
points_df <- bind_rows(plot_data)
blocks_df <- bind_rows(protein_blocks)

# Flip y-axis
max_y <- max(labels_df$y_pos)
labels_df$y_flip <- max_y - labels_df$y_pos + 1
points_df$y_flip <- max_y - points_df$y_pos + 1
blocks_df$ymin_flip <- max_y - blocks_df$ymax + 1
blocks_df$ymax_flip <- max_y - blocks_df$ymin + 1

# Format labels: bold protein names (larger), indented traits (smaller)
labels_df <- labels_df %>%
  mutate(
    label_formatted = ifelse(
      is_header,
      paste0("<b style='font-size:9pt'>", label, "</b>"),
      paste0("<span style='font-size:7.5pt'>&nbsp;&nbsp;&nbsp;", label, "</span>")
    )
  )

# All points get CIs - split by HEIDI for styling only
points_pass <- points_df %>% filter(heidi_pass)
points_fail <- points_df %>% filter(!heidi_pass)

# Nature-quality forest plot
p <- ggplot() +

 # Alternating background stripes
  geom_rect(
    data = blocks_df %>% filter(odd),
    aes(ymin = ymin_flip, ymax = ymax_flip),
    xmin = -Inf, xmax = Inf,
    fill = "grey94",
    color = NA
  ) +

  # Zero reference line
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.3,
    color = "grey50"
  ) +

  # 95% CI lines - ALL points get CIs (HEIDI pass: solid)
  geom_segment(
    data = points_pass,
    aes(x = beta_lower_plot, xend = beta_upper_plot, y = y_flip, yend = y_flip),
    linewidth = 0.4,
    color = "grey30",
    lineend = "butt"
  ) +

  # 95% CI lines (HEIDI fail: dashed)
  geom_segment(
    data = points_fail,
    aes(x = beta_lower_plot, xend = beta_upper_plot, y = y_flip, yend = y_flip),
    linewidth = 0.35,
    linetype = "21",
    color = "grey50",
    lineend = "butt"
  ) +

  # Arrows for truncated CIs (left)
  geom_segment(
    data = points_df %>% filter(ci_truncated_left),
    aes(x = -0.97, xend = -1, y = y_flip, yend = y_flip),
    arrow = arrow(length = unit(1, "mm"), type = "closed"),
    linewidth = 0.3,
    color = "grey30"
  ) +

  # Arrows for truncated CIs (right)
  geom_segment(
    data = points_df %>% filter(ci_truncated_right),
    aes(x = 0.97, xend = 1, y = y_flip, yend = y_flip),
    arrow = arrow(length = unit(1, "mm"), type = "closed"),
    linewidth = 0.3,
    color = "grey30"
  ) +

  # Points: circles with black border (standard forest plot style)
  geom_point(
    data = points_pass,
    aes(x = beta_plot, y = y_flip, size = neglogp_cap, fill = group),
    shape = 21,
    color = "black",
    stroke = 0.3
  ) +

  # Points (HEIDI fail - open circles)
  geom_point(
    data = points_fail,
    aes(x = beta_plot, y = y_flip, size = neglogp_cap, color = group),
    shape = 21,
    fill = "white",
    stroke = 0.5
  ) +

  # Y-axis
  scale_y_continuous(
    breaks = labels_df$y_flip,
    labels = labels_df$label_formatted,
    expand = expansion(add = c(0.5, 0.8))
  ) +

  # Colors
  scale_fill_manual(
    values = group_colors,
    name = NULL,
    guide = guide_legend(order = 1)
  ) +
  scale_color_manual(
    values = group_colors,
    guide = "none"
  ) +

  # Point size - smaller range so CIs always visible
  scale_size_continuous(
    name = "SMR significance",
    range = c(1.2, 3),
    breaks = c(5, 20, 40),
    limits = c(0, 50),
    guide = guide_legend(order = 2)
  ) +

  # X-axis: -1 to 1
  scale_x_continuous(
    limits = c(-1.02, 1.02),
    breaks = c(-1, -0.5, 0, 0.5, 1),
    expand = c(0, 0)
  ) +

  # Labels
  labs(
    x = "Effect size",
    y = NULL
  ) +

  # Clean Nature theme
  theme_classic(base_size = 9) +
  theme(
    text = element_text(family = "sans"),

    # Y-axis labels with HTML/markdown
    axis.text.y = ggtext::element_markdown(
      hjust = 1,
      color = "black",
      margin = margin(r = 2)
    ),

    # X-axis
    axis.text.x = element_text(size = 8, color = "black"),
    axis.title.x = element_text(size = 9, color = "black", margin = margin(t = 4)),

    # Thin axis lines
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    axis.line.x = element_line(linewidth = 0.3, color = "black"),
    axis.ticks.x = element_line(linewidth = 0.25, color = "black"),
    axis.ticks.length.x = unit(1.2, "mm"),

    # Compact legend at bottom
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.margin = margin(t = 2, b = 0),
    legend.title = element_text(size = 7.5),
    legend.text = element_text(size = 7),
    legend.key.size = unit(3, "mm"),
    legend.spacing.x = unit(3, "mm"),
    legend.background = element_blank(),
    legend.box.spacing = unit(2, "mm"),

    # Tight margins
    plot.margin = margin(t = 4, r = 8, b = 2, l = 2),

    panel.border = element_blank(),
    panel.grid = element_blank(),
    panel.background = element_blank()
  ) +

  # Legend styling
  guides(
    fill = guide_legend(
      title = NULL,
      override.aes = list(size = 2.5),
      nrow = 1
    ),
    size = guide_legend(
      title = "SMR significance",
      nrow = 1,
      override.aes = list(shape = 21, fill = "grey50", stroke = 0.3)
    )
  ) +

  # Allow drawing outside plot panel (for stripes to extend to labels)
  coord_cartesian(clip = "off")

# Figure dimensions - compact
fig_height <- max(6, nrow(labels_df) * 0.16 + 1)
fig_width <- 5

# Convert to gtable and extend stripes across y-axis labels
library(grid)
library(gtable)

g <- ggplotGrob(p)

# Find positions
panel_pos <- g$layout[g$layout$name == "panel", ]
axis_l_pos <- g$layout[g$layout$name == "axis-l", ]

# Get the y-axis range for coordinate conversion
y_range <- range(labels_df$y_flip)
y_min <- min(y_range) - 0.5 - 0.8  # Account for expansion(add = c(0.5, 0.8))
y_max <- max(y_range) + 0.5 + 0.8
y_span <- y_max - y_min

# Create a grob with stripes for the axis-l area
stripe_grobs <- gList()
for (i in seq_len(nrow(blocks_df))) {
  if (blocks_df$odd[i]) {
    # Normalized positions (0-1 within the y range)
    ymin_norm <- (blocks_df$ymin_flip[i] - y_min) / y_span
    ymax_norm <- (blocks_df$ymax_flip[i] - y_min) / y_span

    stripe_grobs <- gList(stripe_grobs, rectGrob(
      x = 0, width = 1,
      y = ymin_norm, height = ymax_norm - ymin_norm,
      just = c("left", "bottom"),
      gp = gpar(fill = "grey94", col = NA)
    ))
  }
}

# Create a gTree containing all stripes
stripe_tree <- gTree(children = stripe_grobs)

# Add stripes behind the axis-l content
if (nrow(axis_l_pos) > 0) {
  # Get the current axis-l grob
  axis_l_idx <- which(g$layout$name == "axis-l")

  # Create a new grob that combines stripes + axis labels
  combined_grob <- grobTree(
    stripe_tree,
    g$grobs[[axis_l_idx]]
  )

  # Replace the axis-l grob
  g$grobs[[axis_l_idx]] <- combined_grob
}

# Save outputs using the modified gtable
tryCatch({
  pdf("forest_plots/forest_multitrait_proteins.pdf",
      width = fig_width, height = fig_height)
  grid.draw(g)
  dev.off()
}, error = function(e) {
  message("PDF save error: ", e$message)
})

png("forest_plots/forest_multitrait_proteins.png",
    width = fig_width, height = fig_height, units = "in", res = 600, bg = "white")
grid.draw(g)
dev.off()

cat("Saved forest plots:\n")
cat(sprintf("  Dimensions: %.1f x %.1f inches\n", fig_width, fig_height))
