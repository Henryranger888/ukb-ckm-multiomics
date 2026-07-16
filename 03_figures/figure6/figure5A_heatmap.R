# Figure 5A: Protein-Trait Heatmap (Original orientation: proteins on Y, traits on X)
# Order proteins by domain breadth (kidney-only → kidney+metabolic → cross-domain)
# Tier 1 (HEIDI pass) = RED, Tier 2 (HEIDI fail) = BLUE with reduced transparency
# Cross-trait hub proteins marked in red on y-axis

library(tidyverse)

setwd("/path/to/data/ukb_analysis")

# ============================================================================
# Define cross-trait hub proteins (13 proteins)
# ============================================================================
cross_trait_proteins <- c("AKR1C4", "ANGPTL3", "CD300LG", "CTSB", "GALNT2", "GSTA3",
                          "IL1RN", "INHBB", "INHBC", "LCAT", "NCAN", "SDC1", "SDHB")

# ============================================================================
# Load Tier 1 & Tier 2 proteins
# DATA VERSION NOTE: the published heatmap has 68 proteins. tier3_heidi_pass.csv
# was regenerated (2026-01-29), adding 4 single-trait proteins (BMP6, C2CD2L ->
# eGFR; NUDT5, FN1 -> CAD) that give 72 proteins. Use the analysis-freeze snapshot
# of this file to reproduce the published 68-protein figure exactly.
# ============================================================================
tier_data <- read.csv("comprehensive_summary/tier3_heidi_pass.csv") %>%
  filter(omic_type == "proteomics")

target_proteins <- unique(tier_data$feature)
cat("Total Tier 1 proteins:", length(target_proteins), "\n")

# Trait to domain mapping
trait_to_domain <- c(
  "eGFR" = "Kidney",
  "CAD" = "Cardiovascular", "SBP" = "Cardiovascular", "DBP" = "Cardiovascular",
  "BMI" = "Metabolic", "T2DM" = "Metabolic", "LDL" = "Metabolic", "HDL" = "Metabolic", "TG" = "Metabolic"
)

# Domain colors
domain_colors <- c(
  "Kidney" = "#37AB78",
  "Cardiovascular" = "#F94141",
  "Metabolic" = "#589FF3"
)

# Load SMR data
smr_files <- list(
  "eGFR" = "check_smr/eGFR_pGWAS.tsv",
  "CAD" = "check_smr/CAD_pGWAS.tsv", "SBP" = "check_smr/SBP_pGWAS.tsv", "DBP" = "check_smr/DBP_pGWAS.tsv",
  "BMI" = "check_smr/BMI_pGWAS.tsv", "T2DM" = "check_smr/T2DM_pGWAS.tsv",
  "LDL" = "check_smr/LDL_pGWAS.tsv", "HDL" = "check_smr/HDL_pGWAS.tsv", "TG" = "check_smr/TG_pGWAS.tsv"
)

# Build edge dataframe with HEIDI status
all_edges <- data.frame()
for (trait_name in names(smr_files)) {
  file_path <- smr_files[[trait_name]]
  if (file.exists(file_path)) {
    smr_data <- read.delim(file_path)
    
    matching <- smr_data %>%
      filter(Gene %in% target_proteins) %>%
      mutate(
        protein = as.character(Gene),
        trait = trait_name,
        p_smr = as.numeric(SMR_p_SMR),
        p_heidi = as.numeric(SMR_p_HEIDI),
        heidi_pass = p_heidi >= 0.01
      ) %>%
      filter(p_smr < 0.05/nrow(smr_data)) %>%
      select(protein, trait, p_smr, heidi_pass)

    if (nrow(matching) > 0) {
      all_edges <- bind_rows(all_edges, matching)
    }
  }
}

# Add domain and -log10(p)
all_edges <- all_edges %>%
  mutate(
    domain = trait_to_domain[trait],
    neglogp = pmin(-log10(p_smr), 50)
  )

cat("Total associations:", nrow(all_edges), "\n")
cat("  HEIDI pass:", sum(all_edges$heidi_pass), "\n")
cat("  HEIDI fail:", sum(!all_edges$heidi_pass), "\n")

# ============================================================================
# Determine domain breadth for each protein (for ordering)
# ============================================================================
# Count traits per protein
trait_counts <- all_edges %>%
  group_by(protein) %>%
  summarise(n_traits = n(), .groups = "drop")

protein_domains <- all_edges %>%
  group_by(protein) %>%
  summarise(
    domains = list(unique(domain)),
    n_domains = n_distinct(domain),
    has_kidney = "Kidney" %in% domain,
    has_cv = "Cardiovascular" %in% domain,
    has_metab = "Metabolic" %in% domain,
    best_p = min(p_smr),
    .groups = "drop"
  ) %>%
  left_join(trait_counts, by = "protein") %>%
  mutate(
    # Create breadth category
    breadth_cat = case_when(
      n_domains == 1 & has_kidney ~ 1,      # Kidney-only
      n_domains == 1 & has_cv ~ 2,          # CV-only
      n_domains == 1 & has_metab ~ 3,       # Metabolic-only
      n_domains == 2 ~ 4,                   # Two domains
      n_domains >= 3 ~ 5                    # Cross-domain (3 domains)
    )
  )

# Order proteins: by breadth category, then by number of traits (ascending = more traits at bottom)
protein_order <- protein_domains %>%
  arrange(breadth_cat, n_traits, best_p) %>%
  pull(protein)

# ============================================================================
# Create plot data (ORIGINAL: proteins on Y, traits on X)
# ============================================================================
trait_order <- c("eGFR", "CAD", "SBP", "DBP", "BMI", "T2DM", "LDL", "HDL", "TG")

full_grid <- expand.grid(
  protein = protein_order,
  trait = trait_order,
  stringsAsFactors = FALSE
)

plot_data <- full_grid %>%
  left_join(all_edges %>% select(protein, trait, neglogp, heidi_pass), 
            by = c("protein", "trait")) %>%
  mutate(
    protein = factor(protein, levels = rev(protein_order)),  # Reverse for Y-axis (bottom to top)
    trait = factor(trait, levels = trait_order),
    has_data = !is.na(neglogp),
    fill_val = neglogp
  )

# ============================================================================
# Build heatmap (proteins on Y, traits on X)
# ============================================================================
n_proteins <- length(protein_order)
n_traits <- length(trait_order)

# Protein label data for y-axis
protein_label_data <- protein_domains %>%
  mutate(
    protein = factor(protein, levels = rev(protein_order)),
    is_cross_trait = protein %in% cross_trait_proteins,
    text_color = ifelse(is_cross_trait, "#C62828", "grey30"),
    text_face = ifelse(is_cross_trait, "bold", "plain")
  )

# Trait header data (domain colors on top)
trait_header <- data.frame(
  trait = factor(trait_order, levels = trait_order),
  domain = trait_to_domain[trait_order]
)

p <- ggplot(plot_data, aes(x = trait, y = protein)) +
  
  # Grey background tiles
  geom_tile(fill = "#F5F5F5", color = "white", linewidth = 0.3) +
  
  # Tier 1 tiles (HEIDI pass) - RED, full opacity
  geom_tile(
    data = plot_data %>% filter(has_data & heidi_pass == TRUE),
    aes(fill = fill_val),
    color = "white",
    linewidth = 0.3,
    alpha = 1
  ) +
  
  # Color scale for -log10(P) - RED for HEIDI Pass
  scale_fill_gradient(
    low = "#FCBBA1",
    high = "#A50F15",
    limits = c(0, 50),
    breaks = c(0, 20, 40),
    name = "HEIDI Pass",
    na.value = "#F5F5F5"
  ) +
  
  # New fill scale for HEIDI Fail
  ggnewscale::new_scale_fill() +
  
  # Tier 2 tiles (HEIDI fail) - BLUE, reduced transparency
  geom_tile(
    data = plot_data %>% filter(has_data & heidi_pass == FALSE),
    aes(fill = fill_val),
    color = "white",
    linewidth = 0.3,
    alpha = 0.35
  ) +
  
  # Color scale for HEIDI Fail - BLUE
  scale_fill_gradient(
    low = "#DEEBF7",
    high = "#08519C",
    limits = c(0, 50),
    breaks = c(0, 20, 40),
    name = "HEIDI Fail",
    na.value = "#F5F5F5"
  ) +
  
  # Domain color bar on top (for traits)
  geom_tile(
    data = trait_header,
    aes(x = trait, y = n_proteins + 1.5),
    fill = domain_colors[trait_header$domain],
    width = 1,
    height = 0.8,
    color = "white",
    linewidth = 0.3,
    inherit.aes = FALSE
  ) +
  
  # Trait labels on domain color bar
  geom_text(
    data = trait_header,
    aes(x = trait, y = n_proteins + 1.5, label = trait),
    color = "white",
    size = 2.8,
    fontface = "bold",
    inherit.aes = FALSE
  ) +
  
  # Axis labels
  scale_x_discrete(position = "bottom") +
  scale_y_discrete(position = "left") +
  
  labs(x = NULL, y = NULL) +
  
  theme_minimal(base_size = 10) +
  theme(
    text = element_text(family = "Helvetica"),
    axis.text.x = element_blank(),
    axis.text.y = element_text(
      size = 7,
      color = protein_label_data$text_color[match(levels(plot_data$protein), protein_label_data$protein)],
      face = protein_label_data$text_face[match(levels(plot_data$protein), protein_label_data$protein)]
    ),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    legend.position = "right",
    legend.title = element_text(size = 8, face = "bold"),
    legend.text = element_text(size = 7),
    legend.key.height = unit(12, "mm"),
    legend.key.width = unit(4, "mm"),
    plot.margin = margin(25, 10, 10, 10)
  ) +
  
  coord_cartesian(clip = "off", ylim = c(0.5, n_proteins + 2))

# ============================================================================
# Save outputs
# ============================================================================
dir.create("forest_plots", showWarnings = FALSE)

plot_width <- 6
plot_height <- max(8, min(16, 2 + n_proteins * 0.12))

ggsave("forest_plots/figure5A_heatmap_tier1.pdf", p,
       width = plot_width, height = plot_height)
ggsave("forest_plots/figure5A_heatmap_tier1.png", p,
       width = plot_width, height = plot_height, dpi = 600, bg = "white")

cat("\nSaved Figure 5A Heatmap:\n")
cat("  - figure5A_heatmap_tier1.pdf\n")
cat("  - figure5A_heatmap_tier1.png\n")
cat("  Dimensions:", plot_width, "x", plot_height, "inches\n")
cat("  Proteins:", n_proteins, "(", sum(protein_order %in% cross_trait_proteins), "cross-trait in red)\n")
cat("  Tier 1 (HEIDI pass, red) | Tier 2 (HEIDI fail, blue, alpha=0.35)\n")
cat("  Ordered by domain breadth: single → dual → cross-domain\n")
