# Scientific Chromosome Lollipop Plot
# Proper cytogenetic chromosome ideogram with banding patterns

library(tidyverse)
library(ggrepel)

# -----------------------------------------------------------------------------
# 1. Load pGWAS SMR Results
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
# 2. GRCh38 Chromosome Data with Centromeres
# -----------------------------------------------------------------------------

# Chromosome lengths and centromere positions (GRCh38, in Mb)
chr_data <- tribble(
  ~Chr, ~length, ~cen_start, ~cen_end,
  "1",  249,  122,  125,
  "2",  243,  93,   96,
  "3",  198,  90,   94,
  "4",  191,  49,   52,
  "5",  182,  47,   51,
  "6",  171,  58,   62,
  "7",  159,  58,   62,
  "8",  146,  44,   47,
  "9",  139,  43,   46,
  "10", 134,  39,   42,
  "11", 135,  51,   55,
  "12", 134,  34,   38,
  "13", 115,  16,   19,
  "14", 107,  16,   19,
  "15", 102,  17,   20,
  "16", 90,   36,   39,
  "17", 83,   23,   27,
  "18", 80,   16,   20,
  "19", 59,   24,   28,
  "20", 65,   27,   30,
  "21", 47,   11,   14,
  "22", 51,   13,   16
)

chr_order <- chr_data$Chr
chr_offsets <- setNames(
  c(0, cumsum(chr_data$length[-nrow(chr_data)])),
  chr_order
)

total_genome <- sum(chr_data$length)

# -----------------------------------------------------------------------------
# 3. Build Scientific Ideogram with Banding
# -----------------------------------------------------------------------------

# Chromosome body (p-arm and q-arm)
ideogram_height <- 1.2
ideogram_y <- -1.5

chr_shapes <- chr_data %>%
  mutate(
    offset = chr_offsets[Chr],
    # P-arm (short arm, before centromere)
    p_start = offset,
    p_end = offset + cen_start,
    # Q-arm (long arm, after centromere)
    q_start = offset + cen_end,
    q_end = offset + length,
    # Centromere position
    cen_mid = offset + (cen_start + cen_end) / 2,
    # Label position
    label_x = offset + length / 2
  )

# Create rounded chromosome ends using polygon approximation
create_chr_polygon <- function(row) {
  offset <- row$offset
  len <- row$length
  cen_start <- row$cen_start
  cen_end <- row$cen_end
  
  # Telomere rounding radius
  r <- 3
  
  # P-arm polygon (rounded left end, tapered to centromere)
  p_arm <- tibble(
    x = c(offset + r, offset + cen_start - 1, offset + cen_start,
          offset + cen_start, offset + cen_start - 1, offset + r,
          offset, offset),
    y = c(ideogram_y + ideogram_height, ideogram_y + ideogram_height, ideogram_y + ideogram_height/2 + 0.15,
          ideogram_y + ideogram_height/2 - 0.15, ideogram_y, ideogram_y,
          ideogram_y + 0.2, ideogram_y + ideogram_height - 0.2),
    arm = "p",
    Chr = row$Chr
  )
  
  # Q-arm polygon (tapered from centromere, rounded right end)
  q_arm <- tibble(
    x = c(offset + cen_end, offset + cen_end + 1, offset + len - r,
          offset + len, offset + len,
          offset + len - r, offset + cen_end + 1, offset + cen_end),
    y = c(ideogram_y + ideogram_height/2 + 0.15, ideogram_y + ideogram_height, ideogram_y + ideogram_height,
          ideogram_y + ideogram_height - 0.2, ideogram_y + 0.2,
          ideogram_y, ideogram_y, ideogram_y + ideogram_height/2 - 0.15),
    arm = "q",
    Chr = row$Chr
  )
  
  bind_rows(p_arm, q_arm)
}

chr_polygons <- chr_shapes %>%
  rowwise() %>%
  group_split() %>%
  map_dfr(~ create_chr_polygon(as.list(.x)))

# Centromere data
centromeres <- chr_shapes %>%
  mutate(
    x = cen_mid,
    y = ideogram_y + ideogram_height / 2
  )

# -----------------------------------------------------------------------------
# 4. Get Protein Loci and Build Trait Lines
# -----------------------------------------------------------------------------

protein_loci <- tier1_df %>%
  group_by(Gene) %>%
  slice_max(neglogP, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(Gene, Chr, Pos) %>%
  mutate(
    offset = chr_offsets[Chr],
    x_pos = offset + Pos / 1e6
  )

protein_trait_counts <- tier1_df %>%
  group_by(Gene) %>%
  summarize(n_traits = n_distinct(Trait), .groups = "drop")

hub_proteins <- protein_trait_counts %>%
  filter(n_traits >= 2) %>%
  pull(Gene)

cat("Found", length(hub_proteins), "cross-trait hub proteins\n")

# Trait colors
trait_colors <- c(
  "eGFR" = "#27AE60", "CAD" = "#E74C3C", "SBP" = "#F39C12", "DBP" = "#E67E22",
  "BMI" = "#3498DB", "T2DM" = "#2980B9", "LDL" = "#9B59B6", "HDL" = "#8E44AD", "TG" = "#71368A"
)
trait_order <- c("eGFR", "CAD", "SBP", "DBP", "BMI", "T2DM", "LDL", "HDL", "TG")

# Build line segments
segment_height <- 0.9
base_y <- ideogram_y + ideogram_height + 0.5

line_data <- tier1_df %>%
  inner_join(protein_loci %>% select(Gene, x_pos), by = "Gene") %>%
  mutate(
    trait_idx = match(Trait, trait_order),
    is_hub = Gene %in% hub_proteins
  ) %>%
  group_by(Gene) %>%
  arrange(trait_idx) %>%
  mutate(
    segment_order = row_number(),
    y_start = base_y + (segment_order - 1) * segment_height,
    y_end = base_y + segment_order * segment_height,
    y_node = y_end
  ) %>%
  ungroup()

stem_data <- line_data %>%
  group_by(Gene, x_pos) %>%
  summarize(y_top = max(y_end), .groups = "drop")

label_data <- stem_data %>%
  filter(Gene %in% hub_proteins)

# -----------------------------------------------------------------------------
# 5. Create Plot
# -----------------------------------------------------------------------------

p <- ggplot() +
  
  # Chromosome polygons (scientific ideogram)
  geom_polygon(
    data = chr_polygons,
    aes(x = x, y = y, group = interaction(Chr, arm)),
    fill = "grey85", color = "grey40", linewidth = 0.3
  ) +
  
  # Centromere markers (constrictions)
  geom_point(
    data = centromeres,
    aes(x = x, y = y),
    shape = 18, size = 2.5, color = "grey30"
  ) +
  
  # Chromosome labels
  geom_text(
    data = chr_shapes,
    aes(x = label_x, y = ideogram_y - 0.8, label = Chr),
    size = 2.8, fontface = "bold", color = "grey30"
  ) +
  
  # Stem lines from chromosome to traits
  geom_segment(
    data = stem_data,
    aes(x = x_pos, xend = x_pos, y = ideogram_y + ideogram_height, yend = y_top),
    color = "grey60", linewidth = 0.25
  ) +
  
  # Trait-colored line segments
  geom_segment(
    data = line_data,
    aes(x = x_pos, xend = x_pos, y = y_start, yend = y_end, color = Trait),
    linewidth = 1.8, lineend = "round"
  ) +
  
  # Significance nodes at end of each trait segment
  geom_point(
    data = line_data,
    aes(x = x_pos, y = y_node, fill = Trait, size = neglogP),
    shape = 21, color = "white", stroke = 0.5, alpha = 0.95
  ) +
  
  # Hub protein labels
  geom_text_repel(
    data = label_data,
    aes(x = x_pos, y = y_top + 0.6, label = Gene),
    size = 2.8, fontface = "bold.italic",
    segment.size = 0.2, segment.color = "grey50",
    box.padding = 0.4, point.padding = 0.15,
    max.overlaps = 30, direction = "x",
    nudge_y = 0.4
  ) +
  
  # Scales
  scale_color_manual(values = trait_colors, name = "Trait") +
  scale_fill_manual(values = trait_colors, guide = "none") +
  scale_size_continuous(
    range = c(2, 8),
    breaks = c(10, 50, 100),
    labels = c("10", "50", "100+"),
    name = expression(-log[10](italic(P)))
  ) +
  scale_x_continuous(
    limits = c(-10, total_genome + 10),
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    limits = c(-3.5, 14),
    expand = c(0, 0)
  ) +
  
  # Theme
  labs(
    title = "Protein cis-pQTL Associations Across the Human Genome",
    subtitle = paste0("Tier 1 (SMR + HEIDI pass) | Each lollipop = protein locus | ",
                      "Colored segments = significant trait associations | Node size = -log10(P)"),
    x = NULL,
    y = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    legend.position = "right",
    legend.title = element_text(size = 9),
    plot.title = element_text(size = 14, face = "bold"),
    plot.subtitle = element_text(size = 9, color = "grey40"),
    plot.margin = margin(10, 15, 10, 10)
  ) +
  guides(
    color = guide_legend(override.aes = list(linewidth = 3)),
    size = guide_legend(override.aes = list(shape = 21, fill = "grey50"))
  )

# -----------------------------------------------------------------------------
# 6. Save Output
# -----------------------------------------------------------------------------
out_dir <- "/path/to/data/ukb_analysis/figure5"

ggsave(
  file.path(out_dir, "scientific_chromosome_lollipop.png"),
  p, width = 16, height = 8, dpi = 300
)

ggsave(
  file.path(out_dir, "scientific_chromosome_lollipop.pdf"),
  p, width = 16, height = 8
)

cat("\nPlot saved to:\n")
cat(" ", file.path(out_dir, "scientific_chromosome_lollipop.png"), "\n")
cat(" ", file.path(out_dir, "scientific_chromosome_lollipop.pdf"), "\n")

# Summary
cat("\n=== Summary ===\n")
cat("Total proteins:", n_distinct(tier1_df$Gene), "\n")
cat("Cross-trait hubs:", length(hub_proteins), "\n")
