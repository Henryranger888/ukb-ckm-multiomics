# Figure 5A. Multi-trait Tier 1 network.
library(ggplot2)
library(dplyr)
library(grid)

script <- if (sys.nframe()) {
  sys.frame(1)$ofile
} else {
  sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
}
source(file.path(dirname(normalizePath(script)), "..", "hub_scores.R"))
args <- commandArgs(trailingOnly = TRUE)
if (length(args)) setwd(args[[1]])
links <- panel_links()
hubs <- compute_hubs(links)

hub_scores <- hubs$scores
all_edges <- arrange(links, match(protein, hub_scores$protein), trait)
# Domain colors (specified palette)
domain_colors <- c(
  "Kidney" = "#37AB78",
  "Cardiovascular" = "#F94141",
  "Metabolic" = "#589FF3"
)
all_edges <- all_edges %>% mutate(edge_strength=pmin(-log10(p_smr),50))
stopifnot(all(all_edges$domain==trait_to_domain[all_edges$trait]))
proteins_with_edges <- hub_scores$protein
n_proteins <- length(proteins_with_edges)

protein_coords <- data.frame(
  name = proteins_with_edges,
  type = "protein",
  x = 0.18,
  y = seq(0.98, 0.02, length.out = n_proteins),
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

# Assign y positions with gaps between domain blocks
# Kidney block at top, CV in middle, Metabolic at bottom
kidney_traits <- trait_coords$name[trait_coords$domain == "Kidney"]
cv_traits <- trait_coords$name[trait_coords$domain == "Cardiovascular"]
metab_traits <- trait_coords$name[trait_coords$domain == "Metabolic"]

# Calculate positions - keep metabolic above protein bottom line (0.02)
y_positions <- c()
current_y <- 0.92

# Kidney block
for (i in seq_along(kidney_traits)) {
  y_positions <- c(y_positions, current_y)
  current_y <- current_y - 0.12
}
current_y <- current_y - 0.08  # Gap between domains

# Cardiovascular block
for (i in seq_along(cv_traits)) {
  y_positions <- c(y_positions, current_y)
  current_y <- current_y - 0.12
}
current_y <- current_y - 0.08  # Gap between domains

# Metabolic block - ensure bottom stays above 0.10
for (i in seq_along(metab_traits)) {
  y_positions <- c(y_positions, current_y)
  current_y <- current_y - 0.12
}

# Reorder to match trait_order
trait_order_grouped <- c(kidney_traits, cv_traits, metab_traits)
trait_coords <- data.frame(
  name = trait_order_grouped,
  domain = trait_to_domain[trait_order_grouped],
  type = "trait",
  x = 0.86,
  y = y_positions,
  stringsAsFactors = FALSE
)

cat("\nTraits (grouped):", paste(trait_order_grouped, collapse = ", "), "\n")

# Create edge coordinates (protein to trait)
edge_coords <- all_edges %>%
  left_join(protein_coords %>% select(name, x, y), by = c("protein" = "name")) %>%
  rename(x_start = x, y_start = y) %>%
  left_join(trait_coords %>% select(name, x, y), by = c("trait" = "name")) %>%
  rename(x_end = x, y_end = y)

# Build the plot

p <- ggplot() +

  # Edge width reflects capped SMR evidence.
  geom_curve(
    data = edge_coords,
    aes(x = x_start, y = y_start, xend = x_end, yend = y_end,
        linewidth = edge_strength, color = domain),
    alpha = 0.55,
    curvature = 0.18,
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

  # --- Protein nodes (size by hub score, tighter range) ---
  geom_point(
    data = protein_coords,
    aes(x = x, y = y, size = Hub),
    shape = 21,
    fill = "#1A1A1A",
    color = "white",
    stroke = 0.4
  ) +

  # --- Trait labels (bold, compact spacing) ---
  geom_text(
    data = trait_coords,
    aes(x = x + 0.03, y = y, label = name),
    hjust = 0,
    size = 5.4,
    fontface = "bold",
    color = "#1A1A1A",
    family = panel_font
  ) +

  # --- Protein labels (smaller, not bold, moved more left) ---
  geom_text(
    data = protein_coords,
    aes(x = x - 0.035, y = y, label = name),
    hjust = 1,
    size = 4.65,
    color = "#303030",
    family = panel_font
  ) +

  # --- Scales ---
  scale_linewidth_continuous(
    name = expression("SMR -log"[10] * italic(P)),
    range = c(0.3, 1.2),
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
    range = c(2.5, 5),
    breaks = c(6, 9, 12),
    guide = guide_legend(
      order = 3,
      title.position = "top",
      override.aes = list(fill = "#1A1A1A", color = "white", stroke = 0.3)
    )
  ) +

  # --- Coordinates and theme ---
  coord_fixed(ratio = 0.6, xlim = c(-0.02, 1.02), ylim = c(-0.02, 1.02), clip = "off") +

  theme_void(base_size = 17) +
  theme(
    text = element_text(family = panel_font),
    plot.background = element_rect(fill = "white", color = NA),
    plot.margin = margin(8, 19, 8, 8),

    # Legend
    legend.position = "right",
    legend.box = "vertical",
    legend.justification = "top",
    legend.margin = margin(t = 0, l = -10, r = 0),
    legend.title = element_text(size = 15, face = "bold"),
    legend.text = element_text(size = 13.5),
    legend.key.height = unit(3.5, "mm"),
    legend.key.width = unit(4, "mm"),
    legend.spacing.y = unit(5, "mm"),
    legend.box.spacing = unit(0, "mm")
  )


export_hub_panel(p, "forest_plots/figure5A_spaghetti_tier1", 7.5, 4.05)
write.csv(hub_scores, "forest_plots/hub_scores_tier1_all.csv", row.names = FALSE)
