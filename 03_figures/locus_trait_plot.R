# Locus-Centric Trait Plot
# Redesigned visualization with locus blocks, HEIDI encoding, trait signatures

library(tidyverse)
library(ggrepel)

# -----------------------------------------------------------------------------
# 1. Load pGWAS SMR Results (All with HEIDI info)
# -----------------------------------------------------------------------------
smr_dir <- "/path/to/data/ukb_analysis/check_smr"

pgwas_files <- list.files(smr_dir, pattern = "_pGWAS\\.tsv$", full.names = TRUE)
pgwas_files <- pgwas_files[!grepl("SUMMARY_pGWAS", pgwas_files)]

read_pgwas <- function(file) {
  trait <- gsub("_pGWAS\\.tsv$", "", basename(file))
  df <- read_tsv(file, show_col_types = FALSE)
  df %>%
    filter(!is.na(SMR_p_SMR), SMR_Status == "SUCCESS") %>%
    mutate(
      Trait = trait,
      Chr = as.character(Chr),
      neglogP = -log10(SMR_p_SMR),
      beta = as.numeric(SMR_b_SMR),
      heidi_pass = HEIDI_Status == "PASS_HEIDI"
    ) %>%
    select(Gene, Chr, Pos, Trait, neglogP, beta, heidi_pass)
}

all_df <- map_dfr(pgwas_files, read_pgwas)

# Filter to Tier 1 (HEIDI pass) for main analysis, keep all for context
tier1_df <- all_df %>% filter(heidi_pass)
cat("Loaded", nrow(tier1_df), "Tier 1 protein-trait associations\n")

# -----------------------------------------------------------------------------
# 2. Define Loci by Lead cis-pQTL per Protein
# -----------------------------------------------------------------------------

# Get representative locus position for each protein
protein_loci <- tier1_df %>%
  group_by(Gene) %>%
  slice_max(neglogP, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(Gene, Chr, Pos) %>%
  arrange(as.numeric(Chr), Pos) %>%
  mutate(locus_idx = row_number())

n_loci <- nrow(protein_loci)
cat("Defined", n_loci, "protein loci\n")

# -----------------------------------------------------------------------------
# 3. Identify Cross-Trait Proteins (for labeling)
# -----------------------------------------------------------------------------

protein_trait_counts <- tier1_df %>%
  group_by(Gene) %>%
  summarize(
    n_traits = n_distinct(Trait),
    trait_list = list(unique(Trait)),
    .groups = "drop"
  )

hub_proteins <- protein_trait_counts %>%
  filter(n_traits >= 2) %>%
  pull(Gene)

cat("Found", length(hub_proteins), "cross-trait hub proteins to label\n")

# -----------------------------------------------------------------------------
# 4. Domain-Grouped Trait Order with Spacing
# -----------------------------------------------------------------------------

# Define trait order by domain
trait_meta <- tribble(
  ~Trait, ~Domain, ~display_order,
  "eGFR",  "Kidney",         1,
  "CAD",   "Cardiovascular", 3,
  "SBP",   "Cardiovascular", 4,
  "DBP",   "Cardiovascular", 5,
  "BMI",   "Metabolic",      7,
  "T2DM",  "Metabolic",      8,
  "LDL",   "Metabolic",      9,
  "HDL",   "Metabolic",      10,
  "TG",    "Metabolic",      11
)

# Domain colors
domain_colors <- c(
  "Kidney" = "#27AE60",
  "Cardiovascular" = "#E74C3C", 
  "Metabolic" = "#3498DB"
)

trait_colors <- trait_meta %>%
  mutate(color = domain_colors[Domain]) %>%
  select(Trait, color) %>%
  deframe()

# -----------------------------------------------------------------------------
# 5. Build Plot Data
# -----------------------------------------------------------------------------

# Join locus indices
plot_df <- tier1_df %>%
  inner_join(protein_loci %>% select(Gene, locus_idx), by = "Gene") %>%
  inner_join(trait_meta, by = "Trait") %>%
  mutate(
    is_hub = Gene %in% hub_proteins,
    # Direction encoding: positive vs negative beta
    direction = ifelse(beta > 0, "positive", "negative"),
    # Size capped for readability
    size_val = pmin(neglogP, 100)  # Cap at 100 for visual balance
  )

# Locus band data (alternating colors by chromosome)
locus_bands <- protein_loci %>%
  mutate(
    xmin = locus_idx - 0.4,
    xmax = locus_idx + 0.4,
    chr_even = as.numeric(Chr) %% 2 == 0
  )

# Hub proteins for labeling
hub_df <- plot_df %>%
  filter(is_hub) %>%
  group_by(Gene, locus_idx) %>%
  slice_max(neglogP, n = 1, with_ties = FALSE) %>%
  ungroup()

# Trait signature data for hub proteins
trait_signature <- tier1_df %>%
  filter(Gene %in% hub_proteins) %>%
  inner_join(protein_loci %>% select(Gene, locus_idx), by = "Gene") %>%
  inner_join(trait_meta, by = "Trait") %>%
  group_by(Gene, locus_idx) %>%
  arrange(display_order) %>%
  mutate(sig_idx = row_number()) %>%
  ungroup()

# -----------------------------------------------------------------------------
# 6. Create Plot
# -----------------------------------------------------------------------------

# Y positions with domain gaps
y_positions <- trait_meta %>%
  arrange(display_order) %>%
  mutate(y = row_number())

n_traits <- nrow(y_positions)

# Domain strips for left margin
domain_strips <- trait_meta %>%
  group_by(Domain) %>%
  summarize(
    ymin = min(display_order) - 0.4,
    ymax = max(display_order) + 0.4,
    .groups = "drop"
  ) %>%
  mutate(color = domain_colors[Domain])

p <- ggplot() +
  
  # Alternating locus bands (chromosome-colored)
  geom_rect(
    data = locus_bands,
    aes(xmin = xmin, xmax = xmax, ymin = 0.5, ymax = n_traits + 0.5),
    fill = ifelse(locus_bands$chr_even, "grey95", "grey88"),
    color = NA
  ) +
  
  # Chromosome color strip at bottom
  geom_rect(
    data = locus_bands,
    aes(xmin = xmin, xmax = xmax, ymin = -0.3, ymax = 0.3),
    fill = ifelse(locus_bands$chr_even, "#4A90A4", "#357ABD"),
    color = "white", linewidth = 0.1
  ) +
  
  # Vertical guide lines for hub proteins only
  geom_segment(
    data = hub_df,
    aes(x = locus_idx, xend = locus_idx, y = 0.3, yend = n_traits + 0.5),
    color = "grey70", linewidth = 0.3, linetype = "dotted"
  ) +
  
  # Main data points - unlabeled proteins (lower alpha)
  geom_point(
    data = plot_df %>% filter(!is_hub),
    aes(x = locus_idx, y = display_order, 
        size = size_val, fill = Trait,
        shape = ifelse(direction == "positive", 21, 24)),
    color = "grey40", stroke = 0.3, alpha = 0.5
  ) +
  
  # Main data points - hub proteins (full alpha, larger)
  geom_point(
    data = plot_df %>% filter(is_hub),
    aes(x = locus_idx, y = display_order,
        size = size_val * 1.3, fill = Trait,
        shape = ifelse(direction == "positive", 21, 24)),
    color = "black", stroke = 0.5, alpha = 0.9
  ) +
  
  # Hub protein labels at top
  geom_text(
    data = hub_df,
    aes(x = locus_idx, y = n_traits + 1.2, label = Gene),
    size = 2.5, fontface = "bold.italic", angle = 45, hjust = 0, vjust = 0.5
  ) +
  
  # Trait signature mini-squares on right margin
  geom_tile(
    data = trait_signature,
    aes(x = n_loci + 1 + sig_idx * 0.3, y = display_order, fill = Trait),
    width = 0.25, height = 0.7, color = "white", linewidth = 0.2
  ) +
  
  # Scales
  scale_fill_manual(values = trait_colors, guide = "none") +
  scale_shape_identity() +
  scale_size_continuous(
    range = c(2, 8),
    breaks = c(10, 50, 100),
    labels = c("10", "50", "100+"),
    name = expression(-log[10](italic(P)))
  ) +
  scale_x_continuous(
    limits = c(0.3, n_loci + 5),
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    breaks = y_positions$display_order,
    labels = y_positions$Trait,
    limits = c(-1, n_traits + 3),
    expand = c(0, 0)
  ) +
  
  # Domain strip on left
  annotate("rect",
    xmin = -2, xmax = -0.5,
    ymin = domain_strips$ymin, ymax = domain_strips$ymax,
    fill = domain_strips$color, alpha = 0.3
  ) +
  annotate("text",
    x = -1.25, y = (domain_strips$ymin + domain_strips$ymax) / 2,
    label = domain_strips$Domain,
    angle = 90, size = 2.5, fontface = "bold", color = domain_strips$color
  ) +
  
  # Theme
  labs(
    title = "Protein cis-pQTL Associations by Trait Locus",
    subtitle = paste0("Tier 1 (HEIDI pass) | ", length(hub_proteins), 
                      " cross-trait proteins labeled | ▲ = positive β, ● = negative β"),
    x = "Protein Locus",
    y = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.y = element_text(size = 10, face = "bold"),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    panel.grid = element_blank(),
    legend.position = "right",
    legend.title = element_text(size = 9),
    plot.title = element_text(size = 13, face = "bold"),
    plot.subtitle = element_text(size = 9, color = "grey40"),
    plot.margin = margin(10, 15, 10, 40)
  ) +
  coord_cartesian(clip = "off")

# -----------------------------------------------------------------------------
# 7. Save Output
# -----------------------------------------------------------------------------
out_dir <- "/path/to/data/ukb_analysis/figure5"

ggsave(
  file.path(out_dir, "locus_trait_plot.png"),
  p, width = 16, height = 8, dpi = 300
)

ggsave(
  file.path(out_dir, "locus_trait_plot.pdf"),
  p, width = 16, height = 8
)

cat("\nPlot saved to:\n")
cat(" ", file.path(out_dir, "locus_trait_plot.png"), "\n")
cat(" ", file.path(out_dir, "locus_trait_plot.pdf"), "\n")

# -----------------------------------------------------------------------------
# 8. Summary
# -----------------------------------------------------------------------------
cat("\n=== Summary ===\n")
cat("Total loci:", n_loci, "\n")
cat("Cross-trait hubs:", length(hub_proteins), "\n")
cat("\nHub proteins and their traits:\n")
print(protein_trait_counts %>% 
        filter(Gene %in% hub_proteins) %>% 
        arrange(desc(n_traits)))
