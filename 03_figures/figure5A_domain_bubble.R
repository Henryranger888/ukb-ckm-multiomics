# Figure 5A: Domain-Bubble Protein-Trait Network
# Nature-style publication figure
# "Tier 1 protein-trait architecture across kidney and cardiometabolic domains"

library(tidyverse)
library(grid)

setwd("/path/to/data/ukb_analysis")

# ============================================================================
# Exact domain colors
# ============================================================================
domain_colors <- c(
  "Kidney" = "#37AB78",
  "Metabolic" = "#589FF3",
 "Cardiovascular" = "#F94141"
)

# Very light tint fills (alpha ~0.10)
bubble_bg_colors <- c(
  "Kidney" = "#37AB7818",
  "Metabolic" = "#589FF318",
  "Cardiovascular" = "#F9414118"
)

neutral_gray <- "#2F2F2F"

trait_to_domain <- c(
  "eGFR" = "Kidney",
  "CAD" = "Cardiovascular", "SBP" = "Cardiovascular", "DBP" = "Cardiovascular",
  "LDL" = "Metabolic", "HDL" = "Metabolic", "TG" = "Metabolic",
  "BMI" = "Metabolic", "T2DM" = "Metabolic"
)

# ============================================================================
# Load and prepare data
# ============================================================================
tier1 <- read.csv("comprehensive_summary/tier3_heidi_pass.csv") %>%
  filter(omic_type == "proteomics")

smr_files <- list(
  "BMI" = "check_smr/BMI_pGWAS.tsv", "CAD" = "check_smr/CAD_pGWAS.tsv",
  "DBP" = "check_smr/DBP_pGWAS.tsv", "eGFR" = "check_smr/eGFR_pGWAS.tsv",
  "HDL" = "check_smr/HDL_pGWAS.tsv", "LDL" = "check_smr/LDL_pGWAS.tsv",
  "SBP" = "check_smr/SBP_pGWAS.tsv", "T2DM" = "check_smr/T2DM_pGWAS.tsv",
  "TG" = "check_smr/TG_pGWAS.tsv"
)

# Build edge dataframe
all_edges <- data.frame()
for (trait_name in names(smr_files)) {
  file_path <- smr_files[[trait_name]]
  if (file.exists(file_path)) {
    smr_data <- read.delim(file_path)
    tier1_proteins <- tier1 %>% filter(trait == trait_name) %>% pull(feature)

    matching <- smr_data %>%
      filter(Gene %in% tier1_proteins) %>%
      mutate(
        protein = as.character(Gene),
        trait = trait_name,
        p_smr = as.numeric(SMR_p_SMR),
        p_heidi = as.numeric(SMR_p_HEIDI),
        heidi_pass = p_heidi >= 0.01
      ) %>%
      filter(heidi_pass) %>%
      select(protein, trait, p_smr, p_heidi, heidi_pass)

    if (nrow(matching) > 0) {
      all_edges <- bind_rows(all_edges, matching)
    }
  }
}

all_edges <- all_edges %>%
  mutate(
    domain = trait_to_domain[trait],
    edge_strength = pmin(-log10(p_smr), 50)
  )

# ============================================================================
# Calculate hub scores and select proteins
# Order by: 3-domain first, then 2-domain, then single-domain
# ============================================================================
hub_scores <- all_edges %>%
  group_by(protein) %>%
  summarize(
    n_domains = n_distinct(domain),
    n_edges = n(),
    total_strength = sum(edge_strength),
    domains_touched = paste(sort(unique(domain)), collapse = "+"),
    .groups = "drop"
  ) %>%
  mutate(
    hub_score = n_domains * 5 + n_edges + 0.02 * total_strength
  ) %>%
  arrange(desc(n_domains), desc(hub_score))

# Select top 10 proteins
selected_proteins <- hub_scores %>%
  head(10) %>%
  pull(protein)

cat("Selected proteins:", length(selected_proteins), "\n")
print(hub_scores %>% filter(protein %in% selected_proteins) %>%
        select(protein, n_domains, n_edges, domains_touched))

# Filter edges
edges <- all_edges %>%
  filter(protein %in% selected_proteins)

# ============================================================================
# Define layout coordinates
# ============================================================================

# Protein positions (left side, ordered by n_domains then hub_score)
protein_info <- hub_scores %>%
  filter(protein %in% selected_proteins) %>%
  arrange(desc(n_domains), desc(hub_score))

n_proteins <- nrow(protein_info)
protein_coords <- data.frame(
  name = protein_info$protein,
  x = 0.18,
  y = seq(0.92, 0.08, length.out = n_proteins),
  n_domains = protein_info$n_domains,
  stringsAsFactors = FALSE
)

# Only include traits that have connections
connected_traits <- unique(edges$trait)
cat("Connected traits:", paste(connected_traits, collapse = ", "), "\n")

# Count traits per domain for sizing boxes
traits_by_domain <- data.frame(
  name = names(trait_to_domain),
  domain = unname(trait_to_domain),
  stringsAsFactors = FALSE
) %>%
  filter(name %in% connected_traits) %>%
  group_by(domain) %>%
  summarize(n_traits = n(), .groups = "drop")

# Trait coordinates - dynamically positioned within each domain box
trait_coords <- data.frame(
  name = names(trait_to_domain),
  domain = unname(trait_to_domain),
  stringsAsFactors = FALSE
) %>%
  filter(name %in% connected_traits) %>%
  group_by(domain) %>%
  mutate(
    n_in_domain = n(),
    idx = row_number()
  ) %>%
  ungroup()

# Calculate domain box sizes and positions based on content
# Grid layout: Kidney (top), Cardiovascular (middle), Metabolic (bottom)
# Box height proportional to number of traits

connected_domains <- unique(trait_coords$domain)
domain_order <- c("Kidney", "Cardiovascular", "Metabolic")
connected_domains <- domain_order[domain_order %in% connected_domains]

# Calculate box dimensions
box_padding <- 0.04
total_height <- 0.92
spacing <- 0.03

# Heights proportional to trait count (min 0.12 for single trait)
domain_heights <- traits_by_domain %>%
  mutate(
    base_height = pmax(0.14, n_traits * 0.08 + 0.06)
  )

# Normalize heights to fit
total_base <- sum(domain_heights$base_height) + (nrow(domain_heights) - 1) * spacing
scale_factor <- total_height / total_base
domain_heights <- domain_heights %>%
  mutate(height = base_height * scale_factor)

# Calculate y positions (top to bottom)
bubble_coords <- data.frame()
current_y <- 0.96

for (d in connected_domains) {
  h <- domain_heights$height[domain_heights$domain == d]
  if (length(h) == 0) next

  ymax <- current_y
  ymin <- current_y - h

  bubble_coords <- rbind(bubble_coords, data.frame(
    domain = d,
    xmin = 0.42,
    xmax = 0.98,
    ymin = ymin,
    ymax = ymax,
    stringsAsFactors = FALSE
  ))

  current_y <- ymin - spacing
}

# Add label positions
bubble_coords <- bubble_coords %>%
  mutate(
    label_x = (xmin + xmax) / 2,
    label_y = ymax - 0.025
  )

# Position traits within their domain boxes
trait_coords <- trait_coords %>%
  left_join(bubble_coords %>% select(domain, xmin, xmax, ymin, ymax), by = "domain") %>%
  mutate(
    # Horizontal spacing
    x_range = xmax - xmin - 0.12,
    x = case_when(
      n_in_domain == 1 ~ (xmin + xmax) / 2,
      n_in_domain == 2 ~ xmin + 0.06 + x_range * (idx - 0.5) / 1.5,
      n_in_domain == 3 ~ xmin + 0.06 + x_range * (idx - 1) / 2,
      n_in_domain <= 5 & idx <= 3 ~ xmin + 0.06 + x_range * (idx - 1) / 2,
      n_in_domain <= 5 & idx > 3 ~ xmin + 0.06 + x_range * (idx - 3.5) / 1.5,
      TRUE ~ xmin + 0.06 + x_range * (idx - 1) / (n_in_domain - 1)
    ),
    # Vertical spacing
    y_range = ymax - ymin - 0.08,
    y = case_when(
      n_in_domain <= 3 ~ (ymin + ymax) / 2 - 0.01,
      n_in_domain <= 5 & idx <= 3 ~ ymax - 0.06 - y_range * 0.3,
      n_in_domain <= 5 & idx > 3 ~ ymin + 0.04 + y_range * 0.2,
      TRUE ~ (ymin + ymax) / 2
    )
  ) %>%
  select(name, domain, x, y)

# ============================================================================
# Create edge coordinates with varied curvature
# ============================================================================
edge_coords <- edges %>%
  left_join(protein_coords %>% select(name, x, y), by = c("protein" = "name")) %>%
  rename(x_start = x, y_start = y) %>%
  left_join(trait_coords %>% select(name, x, y), by = c("trait" = "name")) %>%
  rename(x_end = x, y_end = y) %>%
  mutate(
    edge_width = scales::rescale(edge_strength, to = c(0.4, 1.6), from = c(0, 50)),
    # Vary curvature slightly to reduce overlap
    curvature = case_when(
      domain == "Kidney" ~ 0.15,
      domain == "Cardiovascular" ~ 0.22,
      domain == "Metabolic" ~ 0.28
    ),
    # Alpha varies by domain
    edge_alpha = case_when(
      domain == "Kidney" ~ 0.45,
      domain == "Cardiovascular" ~ 0.40,
      domain == "Metabolic" ~ 0.30
    )
  )

# ============================================================================
# Build the plot
# ============================================================================
p <- ggplot() +

  # --- Protein panel background (very light, no strong border) ---
  geom_rect(
    aes(xmin = 0.00, xmax = 0.34, ymin = 0.00, ymax = 1.00),
    fill = "#FAFAFA",
    color = "#EEEEEE",
    linewidth = 0.3
  ) +

  # --- Domain bubble backgrounds ---
  geom_rect(
    data = bubble_coords,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    fill = bubble_bg_colors[bubble_coords$domain],
    color = domain_colors[bubble_coords$domain],
    linewidth = 1.1
  ) +

  # --- Edges (curved, by domain with varied curvature) ---
  # Draw Metabolic first (most edges, behind)
  geom_curve(
    data = edge_coords %>% filter(domain == "Metabolic"),
    aes(x = x_start, y = y_start, xend = x_end, yend = y_end,
        linewidth = edge_strength),
    color = domain_colors["Metabolic"],
    alpha = 0.28,
    curvature = 0.28,
    lineend = "round"
  ) +
  # Cardiovascular
  geom_curve(
    data = edge_coords %>% filter(domain == "Cardiovascular"),
    aes(x = x_start, y = y_start, xend = x_end, yend = y_end,
        linewidth = edge_strength),
    color = domain_colors["Cardiovascular"],
    alpha = 0.38,
    curvature = 0.22,
    lineend = "round"
  ) +
  # Kidney on top
  geom_curve(
    data = edge_coords %>% filter(domain == "Kidney"),
    aes(x = x_start, y = y_start, xend = x_end, yend = y_end,
        linewidth = edge_strength),
    color = domain_colors["Kidney"],
    alpha = 0.45,
    curvature = 0.15,
    lineend = "round"
  ) +

  # --- Domain labels (colored, bold) ---
  geom_text(
    data = bubble_coords,
    aes(x = label_x, y = label_y, label = domain),
    color = domain_colors[bubble_coords$domain],
    size = 2.8,
    fontface = "bold",
    family = "sans"
  ) +

  # --- Trait nodes (white fill, colored outline, smaller) ---
  geom_point(
    data = trait_coords,
    aes(x = x, y = y),
    fill = "white",
    color = domain_colors[trait_coords$domain],
    shape = 21,
    size = 4.5,
    stroke = 1.4
  ) +

  # Trait labels (below nodes)
  geom_text(
    data = trait_coords,
    aes(x = x, y = y - 0.045, label = name),
    color = domain_colors[trait_coords$domain],
    size = 2.2,
    fontface = "bold",
    family = "sans"
  ) +

  # --- Protein nodes (dark gray, thin white outline) ---
  geom_point(
    data = protein_coords,
    aes(x = x, y = y),
    fill = neutral_gray,
    color = "white",
    shape = 21,
    size = 3.5,
    stroke = 0.4
  ) +

  # Protein labels (left of nodes)
  geom_text(
    data = protein_coords,
    aes(x = x - 0.025, y = y, label = name),
    hjust = 1,
    size = 2.4,
    color = "#303030",
    family = "sans"
  ) +

  # --- Scales ---
  scale_linewidth_continuous(
    range = c(0.4, 1.6),
    guide = "none"
  ) +

  # --- Coordinates and theme ---
  coord_fixed(ratio = 0.85, xlim = c(-0.01, 1.01), ylim = c(-0.01, 1.01), clip = "off") +

  theme_void(base_size = 9) +
  theme(
    text = element_text(family = "sans"),
    plot.margin = margin(5, 5, 5, 5),
    plot.background = element_rect(fill = "white", color = NA)
  )

# ============================================================================
# Save outputs
# ============================================================================
dir.create("forest_plots", showWarnings = FALSE)

# Vector PDF
tryCatch({
  ggsave("forest_plots/figure5A.pdf", p,
         width = 5, height = 4, device = cairo_pdf)
}, error = function(e) {
  ggsave("forest_plots/figure5A.pdf", p,
         width = 5, height = 4)
})

# High-res PNG
ggsave("forest_plots/figure5A.png", p,
       width = 5, height = 4, dpi = 600, bg = "white")

cat("\nSaved Figure 5A:\n")
cat("  - figure5A.pdf (vector)\n")
cat("  - figure5A.png (600 dpi)\n")
cat("  Dimensions: 5 x 4 inches\n")
