# Single Linear Genome Ideogram with Trait Bubbles
# High-quality chromosome visualization with protein loci and trait markers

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
      Chr = as.character(Chr)
    ) %>%
    select(Gene, Chr, Pos, Trait, SMR_p_SMR)
}

tier1_df <- map_dfr(pgwas_files, read_pgwas)
cat("Loaded", nrow(tier1_df), "Tier 1 protein-trait associations\n")

# -----------------------------------------------------------------------------
# 2. Identify Cross-Trait Proteins
# -----------------------------------------------------------------------------
protein_positions <- tier1_df %>%
  group_by(Gene) %>%
  slice(1) %>%
  ungroup() %>%
  select(Gene, Chr, Pos)

protein_trait_counts <- tier1_df %>%
  group_by(Gene) %>%
  summarize(
    n_traits = n_distinct(Trait),
    traits = paste(sort(unique(Trait)), collapse = ", "),
    .groups = "drop"
  ) %>%
  left_join(protein_positions, by = "Gene")

hub_proteins <- protein_trait_counts %>%
  filter(n_traits >= 2) %>%
  pull(Gene)

cat("Found", length(hub_proteins), "cross-trait hub proteins\n")

# -----------------------------------------------------------------------------
# 3. Chromosome Data and Cumulative Positions
# -----------------------------------------------------------------------------

# GRCh38 chromosome lengths (Mb)
chr_lengths <- c(
  "1" = 249, "2" = 243, "3" = 198, "4" = 191, "5" = 182, "6" = 171,
  "7" = 159, "8" = 146, "9" = 139, "10" = 134, "11" = 135, "12" = 134,
  "13" = 115, "14" = 107, "15" = 102, "16" = 90, "17" = 83, "18" = 80,
  "19" = 59, "20" = 65, "21" = 47, "22" = 51
)

# Calculate cumulative offsets
chr_order <- names(chr_lengths)
chr_offsets <- setNames(
  c(0, cumsum(chr_lengths[-length(chr_lengths)])),
  chr_order
)

total_genome <- sum(chr_lengths)

# Chromosome band data for ideogram visualization
chr_bands <- tibble(
  Chr = chr_order,
  length = chr_lengths[chr_order],
  offset = chr_offsets[chr_order],
  start = offset,
  end = offset + length,
  mid = offset + length / 2
)

# Alternating colors for chromosomes
chr_bands$fill <- ifelse(as.numeric(chr_bands$Chr) %% 2 == 0, "grey80", "grey60")

# Domain colors
domain_colors <- c(
  "eGFR" = "#37AB78",
  "CAD" = "#E74C3C", "SBP" = "#F39C12", "DBP" = "#E67E22",
  "BMI" = "#3498DB", "T2DM" = "#2980B9",
  "LDL" = "#9B59B6", "HDL" = "#8E44AD", "TG" = "#71368A"
)

trait_order <- c("eGFR", "CAD", "SBP", "DBP", "BMI", "T2DM", "LDL", "HDL", "TG")

# -----------------------------------------------------------------------------
# 4. Build Plot Data with Cumulative Positions
# -----------------------------------------------------------------------------

# Add cumulative positions
tier1_df <- tier1_df %>%
  mutate(
    offset = chr_offsets[Chr],
    cumulative_pos = offset + Pos / 1e6
  )

protein_trait_counts <- protein_trait_counts %>%
  mutate(
    offset = chr_offsets[Chr],
    cumulative_pos = offset + Pos / 1e6
  )

# Trait bubbles - stacked vertically above genome line
bubble_spacing <- total_genome * 0.012  # Spacing between bubbles
bubble_base <- 2  # Base y-position for bubbles

bubble_data <- tier1_df %>%
  mutate(
    trait_idx = match(Trait, trait_order),
    y_bubble = bubble_base + (trait_idx - 1) * 0.8
  )

# Tick marks on genome
tick_data <- tier1_df %>%
  distinct(Gene, Chr, Pos, cumulative_pos)

# Labels for hub proteins
label_data <- protein_trait_counts %>%
  filter(Gene %in% hub_proteins) %>%
  mutate(
    y_label = bubble_base + n_traits * 0.8 + 1.5
  )

# -----------------------------------------------------------------------------
# 5. Create Linear Genome Ideogram
# -----------------------------------------------------------------------------

p <- ggplot() +
  
  # Chromosome bands (linear ideogram)
  geom_rect(
    data = chr_bands,
    aes(xmin = start, xmax = end, ymin = 0, ymax = 1.5),
    fill = chr_bands$fill, color = "white", linewidth = 0.5
  ) +
  
  # Chromosome centromere markers (approximate positions)
  geom_segment(
    data = chr_bands,
    aes(x = mid, xend = mid, y = 0, yend = 1.5),
    color = "grey40", linewidth = 0.3, linetype = "dashed"
  ) +
  
  # Chromosome labels below ideogram
  geom_text(
    data = chr_bands,
    aes(x = mid, y = -0.5, label = Chr),
    size = 2.8, fontface = "bold", color = "grey30"
  ) +
  
  # Tick marks from genome to bubbles
  geom_segment(
    data = tick_data,
    aes(x = cumulative_pos, xend = cumulative_pos, y = 1.5, yend = bubble_base - 0.3),
    color = "grey50", linewidth = 0.2
  ) +
  
  # Trait bubbles
  geom_point(
    data = bubble_data,
    aes(x = cumulative_pos, y = y_bubble, fill = Trait),
    shape = 21, size = 3, color = "white", stroke = 0.4, alpha = 0.9
  ) +
  
  # Hub protein labels
  geom_text_repel(
    data = label_data,
    aes(x = cumulative_pos, y = y_label, label = Gene),
    size = 3, fontface = "bold.italic",
    segment.size = 0.3, segment.color = "grey40",
    box.padding = 0.4, point.padding = 0.2,
    max.overlaps = 20, direction = "x",
    nudge_y = 1
  ) +
  
  # Scales
  scale_fill_manual(values = domain_colors, name = "Trait",
                    breaks = trait_order) +
  scale_x_continuous(
    limits = c(-20, total_genome + 20),
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    limits = c(-2, 15),
    expand = c(0, 0)
  ) +
  
  # Theme
  labs(
    title = "Protein cis-pQTL Loci Across the Human Genome",
    subtitle = paste0("Tier 1 associations (SMR + HEIDI pass) | ", 
                      length(hub_proteins), " cross-trait proteins highlighted"),
    x = "Genome Position",
    y = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    panel.grid = element_blank(),
    legend.position = "bottom",
    legend.key.size = unit(0.5, "cm"),
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 10, color = "grey40", hjust = 0.5),
    plot.margin = margin(15, 20, 15, 20)
  ) +
  guides(fill = guide_legend(nrow = 1, override.aes = list(size = 5)))

# -----------------------------------------------------------------------------
# 6. Save Output
# -----------------------------------------------------------------------------
out_dir <- "/path/to/data/ukb_analysis/figure5"

ggsave(
  file.path(out_dir, "genome_ideogram_linear.png"),
  p, width = 16, height = 6, dpi = 300
)

ggsave(
  file.path(out_dir, "genome_ideogram_linear.pdf"),
  p, width = 16, height = 6
)

cat("\nPlot saved to:\n")
cat(" ", file.path(out_dir, "genome_ideogram_linear.png"), "\n")
cat(" ", file.path(out_dir, "genome_ideogram_linear.pdf"), "\n")

# -----------------------------------------------------------------------------
# 7. Summary
# -----------------------------------------------------------------------------
cat("\n=== Summary ===\n")
cat("Total Tier 1 associations:", nrow(tier1_df), "\n")
cat("Unique proteins:", n_distinct(tier1_df$Gene), "\n")
cat("Cross-trait hubs:", length(hub_proteins), "\n")
cat("\nHub proteins:\n")
print(protein_trait_counts %>% filter(Gene %in% hub_proteins) %>% 
        arrange(cumulative_pos) %>%
        select(Gene, Chr, traits))
