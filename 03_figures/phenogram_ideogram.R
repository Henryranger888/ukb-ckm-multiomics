# PhenoGram-Style Ideogram with Trait Bubbles
# Chromosome ideogram with protein loci and colored trait circles

library(tidyverse)
library(ggrepel)

# -----------------------------------------------------------------------------
# 1. Load pGWAS SMR Results (Tier 1 only: HEIDI pass)
# -----------------------------------------------------------------------------
smr_dir <- "/path/to/data/ukb_analysis/check_smr"

pgwas_files <- list.files(smr_dir, pattern = "_pGWAS\\.tsv$", full.names = TRUE)
pgwas_files <- pgwas_files[!grepl("SUMMARY_pGWAS", pgwas_files)]

read_pgwas <- function(file) {
  trait <- gsub("_pGWAS\\.tsv$", "", basename(file))
  df <- read_tsv(file, show_col_types = FALSE)
  df %>%
    filter(!is.na(SMR_p_SMR), SMR_Status == "SUCCESS", HEIDI_Status == "PASS_HEIDI") %>%
    mutate(
      Trait = trait,
      Chr = as.character(Chr)  # Ensure Chr is character for join
    ) %>%
    select(Gene, Chr, Pos, Trait)
}

tier1_df <- map_dfr(pgwas_files, read_pgwas)
cat("Loaded", nrow(tier1_df), "Tier 1 protein-trait associations\n")

# -----------------------------------------------------------------------------
# 2. Identify Cross-Trait Proteins (by Gene name, not exact position)
# -----------------------------------------------------------------------------

# Get representative position for each protein (use most frequent locus)
protein_positions <- tier1_df %>%
  group_by(Gene) %>%
  # Use the first position as representative (or could use most frequent)
  slice(1) %>%
  ungroup() %>%
  select(Gene, Chr, Pos)

# Count traits per protein (by name, not position)
protein_trait_counts <- tier1_df %>%
  group_by(Gene) %>%
  summarize(
    n_traits = n_distinct(Trait),
    traits = paste(sort(unique(Trait)), collapse = ", "),
    .groups = "drop"
  ) %>%
  left_join(protein_positions, by = "Gene")

# Label proteins with ≥2 traits
hub_proteins <- protein_trait_counts %>%
  filter(n_traits >= 2) %>%
  pull(Gene)

cat("Found", length(hub_proteins), "cross-trait hub proteins\n")
cat("Hubs:", paste(hub_proteins, collapse = ", "), "\n")

# -----------------------------------------------------------------------------
# 3. Set Up Chromosome Data
# -----------------------------------------------------------------------------
# GRCh38 chromosome lengths (Mb)
chr_lengths <- tibble(
  Chr = as.character(1:22),
  Length = c(249, 243, 198, 191, 182, 171, 159, 146, 139, 134,
             135, 134, 115, 107, 102, 90, 83, 80, 59, 65, 47, 51)
)

# Domain colors for trait circles
domain_colors <- c(
  "eGFR" = "#37AB78",      # Kidney
  "CAD" = "#E74C3C",       # Cardiovascular
  "SBP" = "#E74C3C",
  "DBP" = "#E74C3C",
  "BMI" = "#3498DB",       # Metabolism
  "T2DM" = "#3498DB",
  "LDL" = "#9B59B6",       # Lipids
  "HDL" = "#9B59B6",
  "TG" = "#9B59B6"
)

# Trait order for consistent positioning
trait_order <- c("eGFR", "CAD", "SBP", "DBP", "BMI", "T2DM", "LDL", "HDL", "TG")

# -----------------------------------------------------------------------------
# 4. Build Ideogram Plot Data
# -----------------------------------------------------------------------------

# Chromosome rectangles
chr_rects <- chr_lengths %>%
  mutate(
    y = row_number(),
    ymin = y - 0.35,
    ymax = y + 0.35,
    xmin = 0,
    xmax = Length
  )

# Build trait bubble data
# For each protein-trait pair, position bubbles offset from chromosome
bubble_offset <- 0.6  # Base offset from chromosome center
bubble_spacing <- 0.12  # Spacing between trait bubbles

bubble_data <- tier1_df %>%
  left_join(chr_lengths, by = "Chr") %>%
  mutate(
    Chr_num = as.numeric(Chr),
    pos_mb = Pos / 1e6,
    trait_idx = match(Trait, trait_order),
    # Stack bubbles vertically above chromosome
    y_bubble = Chr_num + bubble_offset + (trait_idx - 1) * bubble_spacing
  )

# Tick marks on chromosomes
tick_data <- tier1_df %>%
  distinct(Gene, Chr, Pos) %>%
  mutate(
    Chr_num = as.numeric(Chr),
    pos_mb = Pos / 1e6
  )

# Connector lines from tick to first bubble
connector_data <- tier1_df %>%
  group_by(Gene, Chr, Pos) %>%
  summarize(
    first_trait_idx = min(match(Trait, trait_order)),
    .groups = "drop"
  ) %>%
  mutate(
    Chr_num = as.numeric(Chr),
    pos_mb = Pos / 1e6,
    y_start = Chr_num + 0.35,
    y_end = Chr_num + bubble_offset + (first_trait_idx - 1) * bubble_spacing
  )

# Label data for hub proteins
label_data <- protein_trait_counts %>%
  filter(Gene %in% hub_proteins) %>%
  mutate(
    Chr_num = as.numeric(Chr),
    pos_mb = Pos / 1e6,
    y_label = Chr_num + bubble_offset + n_traits * bubble_spacing + 0.3
  )

# -----------------------------------------------------------------------------
# 5. Create PhenoGram-Style Plot
# -----------------------------------------------------------------------------

p <- ggplot() +
  # Chromosome ideogram rectangles
  geom_rect(
    data = chr_rects,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    fill = "grey85", color = "grey50", linewidth = 0.3
  ) +
  
  # Chromosome labels (right side)
  geom_text(
    data = chr_rects,
    aes(x = -8, y = y, label = paste0("chr", Chr)),
    hjust = 1, size = 2.8, fontface = "bold", color = "grey30"
  ) +
  
  # Tick marks on chromosomes
  geom_segment(
    data = tick_data,
    aes(x = pos_mb, xend = pos_mb, y = Chr_num - 0.35, yend = Chr_num + 0.35),
    color = "grey40", linewidth = 0.4
  ) +
  
  # Connector lines (tick to bubbles)
  geom_segment(
    data = connector_data,
    aes(x = pos_mb, xend = pos_mb, y = y_start, yend = y_end),
    color = "grey60", linewidth = 0.2, linetype = "solid"
  ) +
  
  # Trait bubbles
  geom_point(
    data = bubble_data,
    aes(x = pos_mb, y = y_bubble, fill = Trait),
    shape = 21, size = 2.5, color = "white", stroke = 0.3
  ) +
  
  # Labels for hub proteins
  geom_text_repel(
    data = label_data,
    aes(x = pos_mb, y = y_label, label = Gene),
    size = 2.2, fontface = "italic",
    segment.size = 0.15, segment.color = "grey50",
    box.padding = 0.2, point.padding = 0.1,
    max.overlaps = 30, direction = "x",
    nudge_y = 0.3
  ) +
  
  # Scales
  scale_fill_manual(values = domain_colors, name = "Trait") +
  scale_x_continuous(
    limits = c(-15, 260),
    breaks = seq(0, 250, 50),
    labels = paste0(seq(0, 250, 50), " Mb"),
    expand = c(0, 0)
  ) +
  scale_y_reverse(limits = c(23, 0)) +
  
  # Theme
  labs(
    x = "Position",
    y = NULL,
    title = "Protein cis-pQTL Loci with Trait Associations (Tier 1)",
    subtitle = paste0(length(hub_proteins), " cross-trait proteins labeled")
  ) +
  theme_minimal(base_size = 10) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(color = "grey90", linewidth = 0.2),
    legend.position = "bottom",
    legend.key.size = unit(0.4, "cm"),
    plot.title = element_text(size = 12, face = "bold"),
    plot.subtitle = element_text(size = 9, color = "grey40"),
    plot.margin = margin(10, 15, 10, 5)
  ) +
  guides(fill = guide_legend(nrow = 1, override.aes = list(size = 4)))

# -----------------------------------------------------------------------------
# 6. Save Output
# -----------------------------------------------------------------------------
out_dir <- "/path/to/data/ukb_analysis/figure5"

ggsave(
  file.path(out_dir, "phenogram_ideogram.png"),
  p, width = 14, height = 12, dpi = 300
)

ggsave(
  file.path(out_dir, "phenogram_ideogram.pdf"),
  p, width = 14, height = 12
)

cat("\nPlot saved to:\n")
cat(" ", file.path(out_dir, "phenogram_ideogram.png"), "\n")
cat(" ", file.path(out_dir, "phenogram_ideogram.pdf"), "\n")

# -----------------------------------------------------------------------------
# 7. Summary
# -----------------------------------------------------------------------------
cat("\n=== Summary ===\n")
cat("Total Tier 1 associations:", nrow(tier1_df), "\n")
cat("Unique proteins:", n_distinct(tier1_df$Gene), "\n")
cat("Cross-trait hubs (≥2 traits):", length(hub_proteins), "\n")
cat("\nHubs:\n")
print(protein_trait_counts %>% filter(Gene %in% hub_proteins) %>% arrange(as.numeric(Chr), Pos))
