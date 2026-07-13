# Trait-Row Genome Plot with Chromosome Color Blocks
# Each trait row shows proteins positioned along genome, with SMR P-value as node size

library(tidyverse)
library(ggrepel)

# -----------------------------------------------------------------------------
# 1. Load pGWAS SMR Results (Tier 1: HEIDI pass)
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
      Chr = as.character(Chr),
      neglogP = -log10(SMR_p_SMR)
    ) %>%
    select(Gene, Chr, Pos, Trait, neglogP)
}

tier1_df <- map_dfr(pgwas_files, read_pgwas)
cat("Loaded", nrow(tier1_df), "Tier 1 protein-trait associations\n")

# -----------------------------------------------------------------------------
# 2. Chromosome Data and Cumulative Positions
# -----------------------------------------------------------------------------

chr_lengths <- c(
  "1" = 249, "2" = 243, "3" = 198, "4" = 191, "5" = 182, "6" = 171,
  "7" = 159, "8" = 146, "9" = 139, "10" = 134, "11" = 135, "12" = 134,
  "13" = 115, "14" = 107, "15" = 102, "16" = 90, "17" = 83, "18" = 80,
  "19" = 59, "20" = 65, "21" = 47, "22" = 51
)

chr_order <- names(chr_lengths)
chr_offsets <- setNames(
  c(0, cumsum(chr_lengths[-length(chr_lengths)])),
  chr_order
)

total_genome <- sum(chr_lengths)

# Add cumulative position
tier1_df <- tier1_df %>%
  mutate(
    offset = chr_offsets[Chr],
    cumulative_pos = offset + Pos / 1e6
  )

# -----------------------------------------------------------------------------
# 3. Identify Cross-Trait Proteins for Labeling
# -----------------------------------------------------------------------------
protein_positions <- tier1_df %>%
  group_by(Gene) %>%
  slice_max(neglogP, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(Gene, Chr, Pos, cumulative_pos)

protein_trait_counts <- tier1_df %>%
  group_by(Gene) %>%
  summarize(n_traits = n_distinct(Trait), .groups = "drop")

hub_proteins <- protein_trait_counts %>%
  filter(n_traits >= 2) %>%
  pull(Gene)

cat("Found", length(hub_proteins), "cross-trait hub proteins\n")

# -----------------------------------------------------------------------------
# 4. Build Chromosome Background Rectangles
# -----------------------------------------------------------------------------

trait_order <- c("eGFR", "CAD", "SBP", "DBP", "BMI", "T2DM", "LDL", "HDL", "TG")
n_traits <- length(trait_order)

# Create chromosome background data for each trait row
chr_backgrounds <- expand_grid(
  Chr = chr_order,
  Trait = trait_order
) %>%
  mutate(
    trait_idx = match(Trait, trait_order),
    ymin = trait_idx - 0.45,
    ymax = trait_idx + 0.45,
    xmin = chr_offsets[Chr],
    xmax = chr_offsets[Chr] + chr_lengths[Chr],
    # Alternating colors
    fill = ifelse(as.numeric(Chr) %% 2 == 0, "grey90", "grey98")
  )

# Chromosome labels at bottom
chr_labels <- tibble(
  Chr = chr_order,
  x = chr_offsets[chr_order] + chr_lengths[chr_order] / 2,
  y = -1.5
)

# Chromosome ideogram bar at bottom (y = -1 to 0)
chr_ideogram <- tibble(
  Chr = chr_order,
  xmin = chr_offsets[chr_order],
  xmax = chr_offsets[chr_order] + chr_lengths[chr_order],
  ymin = -0.8,
  ymax = 0,
  fill = ifelse(as.numeric(Chr) %% 2 == 0, "#4A90A4", "#357ABD")  # Blue shades
)

# -----------------------------------------------------------------------------
# 5. Prepare Plot Data
# -----------------------------------------------------------------------------

# Add trait index for y-position
plot_df <- tier1_df %>%
  mutate(
    trait_idx = match(Trait, trait_order),
    is_hub = Gene %in% hub_proteins
  )

# Label data for hub proteins (show at their most significant trait)
label_df <- plot_df %>%
  filter(is_hub) %>%
  group_by(Gene) %>%
  slice_max(neglogP, n = 1, with_ties = FALSE) %>%
  ungroup()

# Domain colors for nodes
domain_colors <- c(
  "eGFR" = "#27AE60",      # Kidney - green
  "CAD" = "#E74C3C",       # CV - red
  "SBP" = "#E74C3C",
  "DBP" = "#E74C3C",
  "BMI" = "#3498DB",       # Metabolic - blue
  "T2DM" = "#3498DB",
  "LDL" = "#9B59B6",       # Lipids - purple
  "HDL" = "#9B59B6",
  "TG" = "#9B59B6"
)

# -----------------------------------------------------------------------------
# 6. Create Plot
# -----------------------------------------------------------------------------

p <- ggplot() +
  
  # Chromosome ideogram bar at bottom
  geom_rect(
    data = chr_ideogram,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    fill = chr_ideogram$fill, color = "white", linewidth = 0.3
  ) +
  
  # Chromosome background color blocks for trait rows
  geom_rect(
    data = chr_backgrounds,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    fill = chr_backgrounds$fill, color = NA
  ) +
  
  # Vertical chromosome separators
  geom_vline(
    xintercept = chr_offsets[-1],
    color = "grey70", linewidth = 0.2
  ) +
  
  # Connector lines from nodes to ideogram
  geom_segment(
    data = plot_df,
    aes(x = cumulative_pos, xend = cumulative_pos, 
        y = trait_idx - 0.4, yend = 0),
    color = "grey70", linewidth = 0.15, alpha = 0.5
  ) +
  
  # Protein nodes with size = significance
  geom_point(
    data = plot_df,
    aes(x = cumulative_pos, y = trait_idx, size = neglogP, fill = Trait),
    shape = 21, color = "white", stroke = 0.4, alpha = 0.85
  ) +
  
  # Hub protein labels
  geom_text_repel(
    data = label_df,
    aes(x = cumulative_pos, y = trait_idx, label = Gene),
    size = 2.5, fontface = "bold.italic",
    segment.size = 0.2, segment.color = "grey50",
    box.padding = 0.3, point.padding = 0.2,
    max.overlaps = 25, direction = "both",
    nudge_y = 0.4
  ) +
  
  # Chromosome labels
  geom_text(
    data = chr_labels,
    aes(x = x, y = y, label = Chr),
    size = 2.5, fontface = "bold", color = "grey40"
  ) +
  
  # Scales
  scale_fill_manual(values = domain_colors, guide = "none") +
  scale_size_continuous(
    range = c(1.5, 8),
    breaks = c(5, 25, 50, 100),
    labels = c("5", "25", "50", "100"),
    name = expression(-log[10](italic(P)[SMR]))
  ) +
  scale_x_continuous(
    limits = c(-10, total_genome + 10),
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    breaks = 1:n_traits,
    labels = trait_order,
    limits = c(-2, n_traits + 0.8),
    expand = c(0, 0)
  ) +
  
  # Theme
  labs(
    title = "Protein cis-pQTL Associations by Trait",
    subtitle = paste0("Tier 1 (HEIDI pass) | Node size = SMR significance | ", 
                      length(hub_proteins), " cross-trait proteins labeled"),
    x = "Chromosome",
    y = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.y = element_text(size = 10, face = "bold"),
    axis.text.x = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    legend.position = "right",
    legend.title = element_text(size = 9),
    plot.title = element_text(size = 14, face = "bold"),
    plot.subtitle = element_text(size = 9, color = "grey40"),
    plot.margin = margin(10, 15, 10, 10)
  )

# -----------------------------------------------------------------------------
# 7. Save Output
# -----------------------------------------------------------------------------
out_dir <- "/path/to/data/ukb_analysis/figure5"

ggsave(
  file.path(out_dir, "trait_row_genome.png"),
  p, width = 16, height = 7, dpi = 300
)

ggsave(
  file.path(out_dir, "trait_row_genome.pdf"),
  p, width = 16, height = 7
)

cat("\nPlot saved to:\n")
cat(" ", file.path(out_dir, "trait_row_genome.png"), "\n")
cat(" ", file.path(out_dir, "trait_row_genome.pdf"), "\n")

# -----------------------------------------------------------------------------
# 8. Summary
# -----------------------------------------------------------------------------
cat("\n=== Summary ===\n")
cat("Total associations:", nrow(tier1_df), "\n")
cat("Unique proteins:", n_distinct(tier1_df$Gene), "\n")
cat("Cross-trait hubs:", length(hub_proteins), "\n")
cat("\nP-value range: -log10 =", round(range(tier1_df$neglogP), 1), "\n")
