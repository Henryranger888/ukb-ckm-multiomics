# PhenoGram-Style Trait-Chromosome Plot
# Using tier3_heidi_pass.csv as data source (HEIDI p > 0.01 for proteomics)

library(tidyverse)
library(ggrepel)

# -----------------------------------------------------------------------------
# 1. Load Tier 3 Data (HEIDI p > 0.01 for proteomics)
# -----------------------------------------------------------------------------

tier3_file <- "/path/to/data/ukb_analysis/comprehensive_summary/tier3_heidi_pass.csv"
tier3_df <- read_csv(tier3_file, show_col_types = FALSE)

# Filter for proteomics tier3
prot_tier3 <- tier3_df %>%
  filter(omic_type == "proteomics", tier3 == TRUE) %>%
  mutate(neglogP = -log10(pass_both_smr_p)) %>%
  select(Trait = trait, Gene = feature, neglogP)

cat("Loaded", nrow(prot_tier3), "proteomics Tier 3 (HEIDI pass) associations\n")

# -----------------------------------------------------------------------------
# 2. Load Chromosome Positions from pGWAS Files
# -----------------------------------------------------------------------------

smr_dir <- "/path/to/data/ukb_analysis/check_smr"
pgwas_files <- list.files(smr_dir, pattern = "_pGWAS\\.tsv$", full.names = TRUE)
pgwas_files <- pgwas_files[!grepl("SUMMARY_pGWAS", pgwas_files)]

get_positions <- function(file) {
  df <- read_tsv(file, show_col_types = FALSE)
  df %>%
    select(Gene, Chr, Pos) %>%
    mutate(Chr = as.character(Chr)) %>%
    distinct(Gene, .keep_all = TRUE)
}

all_positions <- map_dfr(pgwas_files, get_positions) %>%
  distinct(Gene, .keep_all = TRUE)

# Join Tier3 data with positions
tier1_df <- prot_tier3 %>%
  inner_join(all_positions, by = "Gene")

cat("After joining with positions:", nrow(tier1_df), "associations\n")

# -----------------------------------------------------------------------------
# 3. Chromosome Data and Cumulative Positions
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

# Chromosome band data with centromere positions
chr_data <- tibble(
  Chr = chr_order,
  length = chr_lengths[chr_order],
  offset = chr_offsets[chr_order],
  xmin = offset,
  xmax = offset + length,
  mid = offset + length / 2,
  cen_frac = c(0.49, 0.38, 0.45, 0.26, 0.26, 0.34, 0.36, 0.30, 0.31, 0.29,
               0.38, 0.25, 0.14, 0.15, 0.17, 0.40, 0.28, 0.20, 0.41, 0.41, 0.24, 0.25),
  cen_pos = offset + length * cen_frac
)

# Add cumulative position
tier1_df <- tier1_df %>%
  mutate(
    offset = chr_offsets[Chr],
    cumulative_pos = offset + Pos / 1e6
  )

# -----------------------------------------------------------------------------
# 4. Define Trait Order and Domain Colors
# -----------------------------------------------------------------------------

trait_meta <- tribble(
  ~Trait, ~Domain, ~order,
  "eGFR",  "Kidney",         1,
  "CAD",   "Cardiovascular", 2,
  "SBP",   "Cardiovascular", 3,
  "DBP",   "Cardiovascular", 4,
  "BMI",   "Metabolic",      5,
  "T2DM",  "Metabolic",      6,
  "LDL",   "Metabolic",      7,
  "HDL",   "Metabolic",      8,
  "TG",    "Metabolic",      9
)

domain_colors <- c(
  "Kidney" = "#27AE60",
  "Cardiovascular" = "#E74C3C",
  "Metabolic" = "#9B59B6"
)

# -----------------------------------------------------------------------------
# 5. Identify Cross-Trait Hub Proteins
# -----------------------------------------------------------------------------

protein_trait_counts <- tier1_df %>%
  group_by(Gene) %>%
  summarize(n_traits = n_distinct(Trait), .groups = "drop")

# Dynamic computation: proteins in >= 2 traits
hub_proteins <- protein_trait_counts %>%
  filter(n_traits >= 2) %>%
  pull(Gene)

cat("Found", length(hub_proteins), "cross-trait hub proteins\n")

protein_positions <- tier1_df %>%
  group_by(Gene) %>%
  slice_max(neglogP, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(Gene, Chr, Pos, cumulative_pos)

key_loci <- protein_positions %>%
  filter(Gene %in% hub_proteins)

cat("Hub proteins:", paste(hub_proteins, collapse = ", "), "\n")

# -----------------------------------------------------------------------------
# 6. Build Plot Data
# -----------------------------------------------------------------------------

plot_df <- tier1_df %>%
  inner_join(trait_meta, by = "Trait") %>%
  mutate(Trait = factor(Trait, levels = rev(trait_meta$Trait)))

# -----------------------------------------------------------------------------
# 7. Build Chromosome Polygons
# -----------------------------------------------------------------------------

n_traits <- nrow(trait_meta)
ideogram_y <- 0
chr_height <- 0.6

build_chr_polygon <- function(chr_row, y_center, h) {
  x_start <- chr_row$xmin
  x_end <- chr_row$xmax
  x_cen <- chr_row$cen_pos
  r <- min(3, chr_row$length * 0.05)
  cen_pinch <- h * 0.3
  
  tibble(
    x = c(x_start + r, x_cen - 2, x_cen, x_cen + 2, x_end - r,
          x_end, x_end,
          x_end - r, x_cen + 2, x_cen, x_cen - 2, x_start + r,
          x_start, x_start),
    y = c(y_center + h/2, y_center + h/2, y_center + cen_pinch, y_center + h/2, y_center + h/2,
          y_center + h/2 - 0.1, y_center - h/2 + 0.1,
          y_center - h/2, y_center - h/2, y_center - cen_pinch, y_center - h/2, y_center - h/2,
          y_center - h/2 + 0.1, y_center + h/2 - 0.1),
    Chr = chr_row$Chr
  )
}

chr_polygons <- chr_data %>%
  rowwise() %>%
  group_split() %>%
  map_dfr(~ build_chr_polygon(as.list(.x), ideogram_y, chr_height))

# Hub lines data
hub_lines <- plot_df %>%
  filter(Gene %in% hub_proteins) %>%
  group_by(Gene, cumulative_pos) %>%
  summarize(y_min = min(as.numeric(Trait)), y_max = max(as.numeric(Trait)), .groups = "drop")

# -----------------------------------------------------------------------------
# 8. Create Plot
# -----------------------------------------------------------------------------

p <- ggplot() +
  
  # Alternating chromosome background bands (aligned with chromosome, not below)
  geom_rect(
    data = chr_data %>% filter(as.numeric(Chr) %% 2 == 1),
    aes(xmin = xmin, xmax = xmax, ymin = ideogram_y + chr_height/2, ymax = n_traits + 0.6),
    fill = "grey80", color = NA
  ) +
  
  # Chromosome ideogram polygons (original colors)
  geom_polygon(
    data = chr_polygons,
    aes(x = x, y = y, group = Chr),
    fill = ifelse(rep(as.numeric(chr_data$Chr) %% 2 == 0, each = 14), "#5DADE2", "#3498DB"),
    color = "white", linewidth = 0.3
  ) +
  
  # Dotted vertical lines for cross-trait proteins
  geom_segment(
    data = hub_lines,
    aes(x = cumulative_pos, xend = cumulative_pos, 
        y = n_traits + 0.5, yend = ideogram_y - chr_height/2 - 0.1),
    color = "grey50", linewidth = 0.8, linetype = "dotted"
  ) +
  
  # Data points
  geom_point(
    data = plot_df,
    aes(x = cumulative_pos, y = as.numeric(Trait), size = neglogP, color = Domain),
    alpha = 0.8
  ) +
  
  # Chromosome labels
  geom_text(
    data = chr_data,
    aes(x = mid, y = ideogram_y - 0.8, label = Chr),
    size = 3, fontface = "bold", color = "grey30"
  ) +
  
  # Key loci labels (with manual nudge for INHBB and IL1RN to avoid overlap)
  geom_text(
    data = key_loci %>% filter(!Gene %in% c("INHBB", "IL1RN")),
    aes(x = cumulative_pos, y = ideogram_y - 1.8, label = Gene),
    size = 2.8, angle = 45, hjust = 1, fontface = "bold.italic", color = "black"
  ) +
  # INHBB label (nudged left)
  geom_text(
    data = key_loci %>% filter(Gene == "INHBB"),
    aes(x = cumulative_pos - 8, y = ideogram_y - 1.8, label = Gene),
    size = 2.8, angle = 45, hjust = 1, fontface = "bold.italic", color = "black"
  ) +
  # IL1RN label (nudged right and lower)
  geom_text(
    data = key_loci %>% filter(Gene == "IL1RN"),
    aes(x = cumulative_pos + 8, y = ideogram_y - 2.4, label = Gene),
    size = 2.8, angle = 45, hjust = 1, fontface = "bold.italic", color = "black"
  ) +
  
  # Tick marks (dotted, extending to above protein labels)
  geom_segment(
    data = key_loci,
    aes(x = cumulative_pos, xend = cumulative_pos, 
        y = ideogram_y - chr_height/2, yend = ideogram_y - 1.6),
    color = "grey50", linewidth = 0.8, linetype = "dotted"
  ) +
  
  # Scales
  scale_color_manual(values = domain_colors, name = "Domain") +
  scale_size_continuous(
    range = c(1.5, 8),
    breaks = c(10, 50, 100),
    labels = c("10", "50", "100+"),
    name = expression(-log[10](italic(P)))
  ) +
  scale_x_continuous(limits = c(-5, total_genome + 5), expand = c(0, 0)) +
  scale_y_continuous(
    breaks = 1:n_traits,
    labels = rev(trait_meta$Trait),
    limits = c(ideogram_y - 3, n_traits + 1),
    expand = c(0, 0)
  ) +
  
  # Labels
  labs(x = "Chromosome", y = "Phenotype") +
  
  # Theme
  theme_minimal(base_size = 11) +
  theme(
    axis.text.y = element_text(size = 9, face = "bold"),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.y = element_text(size = 11, face = "bold", margin = margin(r = 15)),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_line(color = "grey95", linewidth = 0.3),
    legend.position = "right",
    plot.margin = margin(10, 15, 40, 10)
  ) +
  coord_cartesian(clip = "off") +
  guides(color = guide_legend(override.aes = list(size = 4)),
         size = guide_legend(override.aes = list(color = "grey50")))

# -----------------------------------------------------------------------------
# 9. Save Output
# -----------------------------------------------------------------------------

out_dir <- "/path/to/data/ukb_analysis/figure7"

ggsave(file.path(out_dir, "figure7_phenogram_style.png"), p, width = 14, height = 8, dpi = 300)
ggsave(file.path(out_dir, "figure7_phenogram_style.pdf"), p, width = 14, height = 8)

cat("\nPlot saved to:\n")
cat(" ", file.path(out_dir, "figure7_phenogram_style.png"), "\n")
cat(" ", file.path(out_dir, "figure7_phenogram_style.pdf"), "\n")

cat("\n=== Summary ===\n")
cat("Total Tier 3 associations:", nrow(tier1_df), "\n")
cat("Traits:", n_traits, "\n")
cat("Cross-trait hubs:", length(hub_proteins), "\n")
