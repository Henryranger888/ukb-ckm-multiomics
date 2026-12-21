# Figure 5A: Spaghetti Network of the 13 cross-trait hub proteins
# Nature-style publication figure
# Dark-on-light minimal aesthetic

library(tidyverse)
library(grid)

script <- if (sys.nframe()) {
  sys.frame(1)$ofile
} else {
  sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
}
source(file.path(dirname(normalizePath(script)), "..", "hub_scores.R"))
args <- commandArgs(trailingOnly = TRUE)
setwd(if (length(args)) args[[1]] else "/path/to/data/ukb_analysis")

# Domain colors (specified palette)
domain_colors <- c(
  "Kidney" = "#37AB78",
  "Cardiovascular" = "#F94141",
  "Metabolic" = "#589FF3"
)

# Cap the plotted edge widths only. Hub scores use the full SMR evidence.
all_edges <- read_hub_links("comprehensive_summary/tier3_heidi_pass.csv") %>%
  mutate(edge_strength = pmin(-log10(p_smr), 50))
hub_scores <- compute_hubs(all_edges)$scores

cat("Total edges:", nrow(all_edges), "\n")
cat("Hub proteins:", nrow(hub_scores), "\n")

# ============================================================================
# Layout: proteins on left (sorted by Hub), traits on right (grouped by domain)
# ============================================================================

# Protein positions (left side, sorted by Hub score descending)
proteins_with_edges <- hub_scores$protein
n_proteins <- length(proteins_with_edges)

protein_coords <- data.frame(
  name = proteins_with_edges,
  type = "protein",
  x = 0.10,  # Left side
  y = seq(0.90, 0.10, length.out = n_proteins),  # Slightly more compact
  stringsAsFactors = FALSE
) %>%
  left_join(hub_scores %>% select(protein, Hub), by = c("name" = "protein"))

# Trait positions (right side, grouped by domain with spacing between blocks)
# Order: Kidney traits, then Cardiovascular, then Metabolic
trait_order <- c("eGFR", "CAD", "SBP", "DBP", "BMI", "T2DM", "LDL", "HDL", "TG")
connected_traits <- unique(all_edges$trait)
trait_order <- trait_order[trait_order %in% connected_traits]

# Create trait coords with domain-grouped spacing
trait_coords <- data.frame(
  name = trait_order,
  domain = trait_to_domain[trait_order],
  stringsAsFactors = FALSE
)

# Assign y positions - match protein y-range (0.90 to 0.10)
kidney_traits <- trait_coords$name[trait_coords$domain == "Kidney"]
cv_traits <- trait_coords$name[trait_coords$domain == "Cardiovascular"]
metab_traits <- trait_coords$name[trait_coords$domain == "Metabolic"]

# Total traits = 9, need to fit in 0.90 to 0.10 range with domain gaps
# Calculate spacing: range = 0.80, 3 domain gaps of 0.06 = 0.18, remaining = 0.62 for 9 traits
n_traits <- length(kidney_traits) + length(cv_traits) + length(metab_traits)
trait_spacing <- 0.08  # Space between traits within domain
domain_gap <- 0.04     # Extra gap between domains

y_positions <- c()
current_y <- 0.90

# Kidney block
for (i in seq_along(kidney_traits)) {
  y_positions <- c(y_positions, current_y)
  current_y <- current_y - trait_spacing
}
current_y <- current_y - domain_gap  # Gap between domains

# Cardiovascular block
for (i in seq_along(cv_traits)) {
  y_positions <- c(y_positions, current_y)
  current_y <- current_y - trait_spacing
}
current_y <- current_y - domain_gap  # Gap between domains

# Metabolic block
for (i in seq_along(metab_traits)) {
  y_positions <- c(y_positions, current_y)
  current_y <- current_y - trait_spacing
}

# Reorder to match trait_order
trait_order_grouped <- c(kidney_traits, cv_traits, metab_traits)
trait_coords <- data.frame(
  name = trait_order_grouped,
  domain = trait_to_domain[trait_order_grouped],
  type = "trait",
  x = 0.88,
  y = y_positions,
  stringsAsFactors = FALSE
)

cat("\nTraits (grouped):", paste(trait_order_grouped, collapse = ", "), "\n")

# ============================================================================
# Create edge coordinates (protein to trait)
# ============================================================================
edge_coords <- all_edges %>%
  left_join(protein_coords %>% select(name, x, y), by = c("protein" = "name")) %>%
  rename(x_start = x, y_start = y) %>%
  left_join(trait_coords %>% select(name, x, y), by = c("trait" = "name")) %>%
  rename(x_end = x, y_end = y) %>%
  mutate(
    # Edge width: narrow range for elegance (0.2 to 0.9 - thinner for more edges)
    edge_width = scales::rescale(edge_strength, to = c(0.2, 0.9), from = c(0, 50))
  )

# ============================================================================
# Build the plot
# ============================================================================

# Scale hub scores to tighter range so they don't dominate
hub_range <- range(protein_coords$Hub)
protein_coords <- protein_coords %>%
  mutate(
    node_size = scales::rescale(Hub, to = c(1.0, 2.5), from = hub_range)  # Much smaller nodes
  )

# Adjust text size based on number of proteins - smaller for better spacing
text_size <- if (n_proteins > 50) 1.2 else if (n_proteins > 30) 1.5 else 1.8

p <- ggplot() +

  # --- Curved edges (color by domain, elegant width) ---
  geom_curve(
    data = edge_coords,
    aes(x = x_start, y = y_start, xend = x_end, yend = y_end,
        linewidth = edge_strength, color = domain),
    alpha = 0.4,  # More transparent for more edges
    curvature = 0.15,
    lineend = "round"
  ) +

  # --- Trait nodes (colored fill, thin black outline) ---
  geom_point(
    data = trait_coords,
    aes(x = x, y = y, fill = domain),
    shape = 21,
    size = 4.5,
    color = "black",
    stroke = 0.4
  ) +

  # --- Protein nodes (size by hub score, much smaller) ---
  geom_point(
    data = protein_coords,
    aes(x = x, y = y, size = Hub),
    shape = 21,
    fill = "#1A1A1A",
    color = "white",
    stroke = 0.2
  ) +

  # --- Trait labels (bold, compact spacing) ---
  geom_text(
    data = trait_coords,
    aes(x = x + 0.03, y = y, label = name),
    hjust = 0,
    size = 2.6,
    fontface = "bold",
    color = "#1A1A1A",
    family = "Helvetica"
  ) +

  # --- Protein labels (smaller for more proteins, tighter spacing) ---
  geom_text(
    data = protein_coords,
    aes(x = x - 0.015, y = y, label = name),
    hjust = 1,
    size = text_size,
    color = "#404040",
    family = "Helvetica"
  ) +

  # --- Scales ---
  scale_linewidth_continuous(
    name = expression("SMR -log"[10] * italic(P)),
    range = c(0.2, 0.9),
    breaks = c(10, 30, 50),
    limits = c(0, 50),
    guide = guide_legend(
      order = 2,
      title.position = "top",
      override.aes = list(color = "grey50")
    )
  ) +

  scale_color_manual(
    values = domain_colors,
    guide = "none"
  ) +

  scale_fill_manual(
    name = "Trait domain",
    values = domain_colors,
    guide = guide_legend(
      order = 1,
      title.position = "top",
      override.aes = list(size = 3.5, stroke = 0.4, color = "black")
    )
  ) +

  scale_size_continuous(
    name = "Hub score",
    range = c(1.0, 2.5),
    breaks = seq(min(hub_scores$Hub), max(hub_scores$Hub), length.out = 3),
    labels = scales::label_number(accuracy = 0.1),
    guide = guide_legend(
      order = 3,
      title.position = "top",
      override.aes = list(fill = "#1A1A1A", color = "white", stroke = 0.3)
    )
  ) +

  # --- Coordinates and theme ---
  coord_cartesian(xlim = c(-0.05, 1.05), ylim = c(0.05, 0.95), clip = "off") +

  theme_void(base_size = 8) +
  theme(
    text = element_text(family = "Helvetica"),
    plot.background = element_rect(fill = "white", color = NA),
    plot.margin = margin(8, 8, 8, 8),

    # Legend styling
    legend.position = "right",
    legend.box = "vertical",
    legend.justification = "top",
    legend.margin = margin(t = 0, l = -10, r = 0),
    legend.title = element_text(size = 7, face = "bold"),
    legend.text = element_text(size = 6.5),
    legend.key.height = unit(3.5, "mm"),
    legend.key.width = unit(4, "mm"),
    legend.spacing.y = unit(5, "mm"),
    legend.box.spacing = unit(0, "mm")
  )

# ============================================================================
# Save outputs
# ============================================================================
dir.create("forest_plots", showWarnings = FALSE)

# Fixed dimensions - compact (10 inches height)
plot_height <- 10

# Vector PDF
pdf_device <- if (capabilities("cairo") && !capabilities("aqua")) cairo_pdf else pdf
ggsave("forest_plots/figure5A_spaghetti_tier1.pdf", p,
       width = 7, height = plot_height, device = pdf_device)

# High-res PNG
ggsave("forest_plots/figure5A_spaghetti_tier1.png", p,
       width = 7, height = plot_height, dpi = 600, bg = "white")

cat("\nSaved Figure 5A Tier 1 Spaghetti Network:\n")
cat("  - figure5A_spaghetti_tier1.pdf (vector)\n")
cat("  - figure5A_spaghetti_tier1.png (600 dpi)\n")
cat("  Dimensions: 7 x", plot_height, "inches\n")
cat("  Total proteins:", n_proteins, "\n")

# Output hub score summary
write.csv(hub_scores, "forest_plots/hub_scores_tier1_all.csv", row.names = FALSE)
cat("\nSaved hub_scores_tier1_all.csv\n")
