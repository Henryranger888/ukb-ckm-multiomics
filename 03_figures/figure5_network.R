# Figure 5: Protein-Trait Bipartite Network and Hub Score Analysis
# Nature-style publication figures (using base ggplot2, no ggraph dependency)
#
# Panel caption for Figure 5A:
# "Bipartite network of Tier 1 protein-trait associations passing HEIDI test.
# Proteins (left) connected to traits (right) grouped by domain: Kidney (green),
# Cardiovascular (red), Metabolic (blue). Edge width proportional to SMR significance
# (-log10 P, capped at 50). Only proteins linking ≥2 domains shown."

library(tidyverse)
library(grid)

setwd("/path/to/data/ukb_analysis")

# Domain color scheme (Nature-style, muted)
domain_colors <- c(
  "Kidney" = "#2E7D32",
  "Cardiovascular" = "#C62828",
  "Metabolic" = "#1565C0"
)

trait_to_domain <- c(
  "eGFR" = "Kidney",
  "CAD" = "Cardiovascular", "SBP" = "Cardiovascular", "DBP" = "Cardiovascular",
  "LDL" = "Metabolic", "HDL" = "Metabolic", "TG" = "Metabolic",
  "BMI" = "Metabolic", "T2DM" = "Metabolic"
)

# Load Tier 1 data (HEIDI-pass)
tier1 <- read.csv("comprehensive_summary/tier3_heidi_pass.csv") %>%
  filter(omic_type == "proteomics")

# Load SMR results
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
        beta = as.numeric(SMR_b_SMR),
        heidi_pass = p_heidi >= 0.01
      ) %>%
      filter(heidi_pass) %>%
      select(protein, trait, p_smr, p_heidi, beta, heidi_pass)

    if (nrow(matching) > 0) {
      all_edges <- bind_rows(all_edges, matching)
    }
  }
}

# Add domain and edge strength
all_edges <- all_edges %>%
  mutate(
    domain = trait_to_domain[trait],
    edge_strength = pmin(-log10(p_smr), 50)
  )

cat("Total Tier 1 HEIDI-pass edges:", nrow(all_edges), "\n")
cat("Unique proteins:", n_distinct(all_edges$protein), "\n")

# ============================================================================
# Hub score calculation (for both figures)
# ============================================================================
hub_scores <- all_edges %>%
  group_by(protein, domain) %>%
  summarize(
    edges_in_domain = n(),
    strength_in_domain = sum(edge_strength),
    .groups = "drop"
  ) %>%
  mutate(
    edges_capped = pmin(edges_in_domain, 2),
    strength_capped = pmin(strength_in_domain, 80)
  ) %>%
  group_by(protein) %>%
  summarize(
    n_domains = n_distinct(domain),
    E = sum(edges_capped),
    S = sum(strength_capped),
    domains_list = paste(sort(unique(domain)), collapse = ","),
    .groups = "drop"
  ) %>%
  mutate(
    hub_score = n_domains + 0.2 * E + 0.1 * S
  ) %>%
  arrange(desc(hub_score))

# ============================================================================
# FIGURE 5A: Bipartite Network (using base ggplot2)
# ============================================================================

# Filter: proteins with >=2 domains OR top 20 by hub score
multi_domain_proteins <- hub_scores %>%
  filter(n_domains >= 2) %>%
  pull(protein)

top20_proteins <- hub_scores %>%
  head(20) %>%
  pull(protein)

selected_proteins <- unique(c(multi_domain_proteins, top20_proteins))

# Cap at 20 for readability
if (length(selected_proteins) > 20) {
  selected_proteins <- hub_scores %>%
    filter(protein %in% selected_proteins) %>%
    head(20) %>%
    pull(protein)
}

cat("Selected proteins for network:", length(selected_proteins), "\n")

# Filter edges
network_edges <- all_edges %>%
  filter(protein %in% selected_proteins)

# Trait node positions (right side, grouped by domain)
trait_positions <- data.frame(
  name = c("eGFR", "CAD", "SBP", "DBP", "BMI", "T2DM", "LDL", "HDL", "TG"),
  domain = c("Kidney", rep("Cardiovascular", 3), rep("Metabolic", 5)),
  x = 1,
  y = c(0.92, 0.74, 0.64, 0.54, 0.38, 0.30, 0.22, 0.14, 0.06),
  stringsAsFactors = FALSE
)

# Protein node positions (left side, sorted by primary domain then hub score)
protein_order <- network_edges %>%
  group_by(protein) %>%
  summarize(
    primary_domain = names(which.max(table(domain))),
    .groups = "drop"
  ) %>%
  left_join(hub_scores %>% select(protein, hub_score, n_domains), by = "protein") %>%
  mutate(
    domain_rank = case_when(
      primary_domain == "Kidney" ~ 1,
      primary_domain == "Cardiovascular" ~ 2,
      primary_domain == "Metabolic" ~ 3
    )
  ) %>%
  arrange(domain_rank, desc(hub_score))

n_proteins <- nrow(protein_order)
protein_positions <- data.frame(
  name = protein_order$protein,
  x = 0,
  y = seq(0.95, 0.05, length.out = n_proteins),
  hub_score = protein_order$hub_score,
  n_domains = protein_order$n_domains,
  stringsAsFactors = FALSE
)

# Create edge coordinates
edge_data <- network_edges %>%
  left_join(protein_positions %>% select(name, x, y),
            by = c("protein" = "name")) %>%
  rename(x_start = x, y_start = y) %>%
  left_join(trait_positions %>% select(name, x, y),
            by = c("trait" = "name")) %>%
  rename(x_end = x, y_end = y)

# Rescale edge width to narrow range (0.3-1.6)
edge_data <- edge_data %>%
  mutate(
    edge_width = scales::rescale(edge_strength, to = c(0.3, 1.6), from = c(0, 50))
  )

# Build plot
p5a <- ggplot() +

  # Edges (using geom_segment for cleaner look)
  geom_segment(
    data = edge_data,
    aes(x = x_start, y = y_start, xend = x_end, yend = y_end,
        linewidth = edge_strength, color = domain),
    alpha = 0.5,
    lineend = "round"
  ) +

  # Trait nodes
  geom_point(
    data = trait_positions,
    aes(x = x, y = y, fill = domain),
    shape = 21,
    size = 5,
    color = "white",
    stroke = 0.5
  ) +

  # Protein nodes (size by hub score)
  geom_point(
    data = protein_positions,
    aes(x = x, y = y, size = hub_score),
    shape = 21,
    fill = "grey25",
    color = "white",
    stroke = 0.3
  ) +

  # Trait labels
  geom_text(
    data = trait_positions,
    aes(x = x + 0.05, y = y, label = name),
    hjust = 0,
    size = 2.8,
    fontface = "bold",
    family = "sans"
  ) +

  # Protein labels
  geom_text(
    data = protein_positions,
    aes(x = x - 0.03, y = y, label = name),
    hjust = 1,
    size = 2.2,
    family = "sans"
  ) +

  # Scales
  scale_linewidth_continuous(
    name = expression(-log[10]*italic(P)[SMR]),
    range = c(0.3, 1.6),
    breaks = c(10, 30, 50),
    limits = c(0, 50),
    guide = guide_legend(order = 2)
  ) +
  scale_color_manual(
    values = domain_colors,
    guide = "none"
  ) +
  scale_fill_manual(
    name = "Domain",
    values = domain_colors,
    guide = guide_legend(order = 1)
  ) +
  scale_size_continuous(
    range = c(2, 5),
    guide = "none"
  ) +

  # Coordinates
  coord_cartesian(xlim = c(-0.2, 1.15), ylim = c(0, 1), clip = "off") +

  # Minimal theme
  theme_void(base_size = 9) +
  theme(
    text = element_text(family = "sans"),
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.margin = margin(t = 5, b = 0),
    legend.title = element_text(size = 7.5, face = "bold"),
    legend.text = element_text(size = 6.5),
    legend.key.height = unit(2.5, "mm"),
    legend.key.width = unit(6, "mm"),
    legend.spacing.x = unit(3, "mm"),
    plot.margin = margin(8, 20, 5, 20)
  ) +

  guides(
    fill = guide_legend(
      order = 1,
      override.aes = list(size = 3.5)
    ),
    linewidth = guide_legend(
      order = 2,
      override.aes = list(color = "grey40")
    )
  )

# Save Figure 5A
dir.create("forest_plots", showWarnings = FALSE)

tryCatch({
  ggsave("forest_plots/figure5A.pdf", p5a, width = 5, height = 6.5,
         device = cairo_pdf)
}, error = function(e) {
  ggsave("forest_plots/figure5A.pdf", p5a, width = 5, height = 6.5)
})

ggsave("forest_plots/figure5A.png", p5a, width = 5, height = 6.5, dpi = 600, bg = "white")

cat("Saved Figure 5A\n")

# ============================================================================
# FIGURE 5B: Hub Score Lollipop Plot
# ============================================================================

# Top 10 hub proteins
top10_hub <- hub_scores %>% head(10)

cat("\nTop 10 Hub Proteins:\n")
print(top10_hub)

write.csv(top10_hub, "forest_plots/hubscore_top10.csv", row.names = FALSE)

# Domain indicators for each protein
domain_indicators <- all_edges %>%
  filter(protein %in% top10_hub$protein) %>%
  distinct(protein, domain)

# Plot data
top10_plot <- top10_hub %>%
  mutate(protein = factor(protein, levels = rev(protein)))

# Domain tick positions
domain_ticks <- domain_indicators %>%
  mutate(protein = factor(protein, levels = levels(top10_plot$protein))) %>%
  mutate(
    tick_x = case_when(
      domain == "Kidney" ~ -0.85,
      domain == "Cardiovascular" ~ -0.5,
      domain == "Metabolic" ~ -0.15
    )
  )

# Lollipop plot
p5b <- ggplot(top10_plot, aes(x = hub_score, y = protein)) +

  # Stems
  geom_segment(
    aes(x = 0, xend = hub_score, y = protein, yend = protein),
    color = "grey65",
    linewidth = 0.5
  ) +

  # Points
  geom_point(
    size = 3,
    fill = "grey20",
    color = "black",
    shape = 21,
    stroke = 0.3
  ) +

  # Domain indicator squares
  geom_point(
    data = domain_ticks,
    aes(x = tick_x, y = protein, fill = domain),
    shape = 22,
    size = 2.6,
    color = "white",
    stroke = 0.25
  ) +

  # Scales
  scale_fill_manual(
    name = "Domain",
    values = domain_colors
  ) +

  scale_x_continuous(
    name = "Hub score",
    limits = c(-1.2, max(top10_plot$hub_score) * 1.05),
    breaks = seq(0, 12, by = 2),
    expand = c(0, 0)
  ) +

  scale_y_discrete(name = NULL) +

  # Nature theme
  theme_classic(base_size = 9) +
  theme(
    text = element_text(family = "sans"),

    axis.text.y = element_text(size = 8.5, color = "black", face = "bold"),
    axis.text.x = element_text(size = 7.5, color = "black"),
    axis.title.x = element_text(size = 8.5, margin = margin(t = 5)),

    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.x = element_line(linewidth = 0.3, color = "black"),
    axis.ticks.x = element_line(linewidth = 0.25, color = "black"),
    axis.ticks.length.x = unit(1.2, "mm"),

    legend.position = "right",
    legend.title = element_text(size = 7.5, face = "bold"),
    legend.text = element_text(size = 7),
    legend.key.size = unit(3, "mm"),
    legend.margin = margin(l = 6),
    legend.background = element_blank(),

    plot.margin = margin(8, 8, 6, 6),
    panel.grid = element_blank()
  ) +

  guides(
    fill = guide_legend(override.aes = list(size = 3))
  )

# Save Figure 5B
tryCatch({
  ggsave("forest_plots/figure5B.pdf", p5b, width = 4.5, height = 3.5,
         device = cairo_pdf)
}, error = function(e) {
  ggsave("forest_plots/figure5B.pdf", p5b, width = 4.5, height = 3.5)
})

ggsave("forest_plots/figure5B.png", p5b, width = 4.5, height = 3.5, dpi = 600, bg = "white")

cat("Saved Figure 5B\n")
cat("Saved hubscore_top10.csv\n")
