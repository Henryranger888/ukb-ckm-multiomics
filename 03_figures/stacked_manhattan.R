# Protein-Centric Stacked Manhattan Plot
# Visualizes protein loci with SMR significance across multiple traits

library(tidyverse)
library(ggrepel)

# -----------------------------------------------------------------------------
# 1. Load pGWAS SMR Results
# -----------------------------------------------------------------------------
smr_dir <- "/path/to/data/ukb_analysis/check_smr"

# List all pGWAS files (exclude SUMMARY which is a different format)
pgwas_files <- list.files(smr_dir, pattern = "_pGWAS\\.tsv$", full.names = TRUE)
pgwas_files <- pgwas_files[!grepl("SUMMARY_pGWAS", pgwas_files)]

# Read and combine all pGWAS files
read_pgwas <- function(file) {
  trait <- gsub("_pGWAS\\.tsv$", "", basename(file))
  df <- read_tsv(file, show_col_types = FALSE)
  
  # Filter to only rows with valid SMR results
  df <- df %>%
    filter(!is.na(SMR_p_SMR), SMR_Status == "SUCCESS") %>%
    mutate(
      Trait = trait,
      neglogP = -log10(SMR_p_SMR)
    ) %>%
    select(Gene, Chr, Pos, Trait, neglogP, HEIDI_Status)
  
  return(df)
}

combined_df <- map_dfr(pgwas_files, read_pgwas)

cat("Loaded", nrow(combined_df), "protein-trait associations across", 
    length(unique(combined_df$Trait)), "traits\n")

# -----------------------------------------------------------------------------
# 2. Calculate Cumulative Genomic Positions
# -----------------------------------------------------------------------------

# Chromosome lengths (GRCh38, approximate in Mb)
chr_lengths <- c(
  "1" = 249, "2" = 243, "3" = 198, "4" = 191, "5" = 182, "6" = 171,
  "7" = 159, "8" = 146, "9" = 139, "10" = 134, "11" = 135, "12" = 134,
  "13" = 115, "14" = 107, "15" = 102, "16" = 90, "17" = 83, "18" = 80,
  "19" = 59, "20" = 65, "21" = 47, "22" = 51
)

# Calculate cumulative chromosome offsets
chr_order <- names(chr_lengths)
chr_offsets <- setNames(
  c(0, cumsum(chr_lengths[-length(chr_lengths)])),
  chr_order
)

# Add cumulative position
combined_df <- combined_df %>%
  mutate(
    Chr = as.character(Chr),
    chr_offset = chr_offsets[Chr],
    cumulative_pos = chr_offset + Pos / 1e6  # Convert bp to Mb
  )

# Calculate midpoints for chromosome labels
chr_midpoints <- data.frame(
  Chr = chr_order,
  mid = chr_offsets[chr_order] + chr_lengths[chr_order] / 2
)

# -----------------------------------------------------------------------------
# 3. Highlight Cross-Trait Proteins
# -----------------------------------------------------------------------------

# Identify proteins appearing in multiple traits
protein_counts <- combined_df %>%
  filter(HEIDI_Status == "PASS_HEIDI") %>%
  group_by(Gene) %>%
  summarize(n_traits = n_distinct(Trait), .groups = "drop") %>%
  filter(n_traits >= 2)

cross_trait_proteins <- protein_counts$Gene
cat("Found", length(cross_trait_proteins), "cross-trait proteins (HEIDI pass, ≥2 traits)\n")

combined_df <- combined_df %>%
  mutate(
    is_cross_trait = Gene %in% cross_trait_proteins,
    tier = case_when(
      HEIDI_Status == "PASS_HEIDI" ~ "Tier 1",
      TRUE ~ "Other"
    )
  )

# -----------------------------------------------------------------------------
# 4. Set Up Trait Order and Colors
# -----------------------------------------------------------------------------

# Define trait order by domain
trait_order <- c("eGFR", "CAD", "SBP", "DBP", "BMI", "T2DM", "LDL", "HDL", "TG")
domain_map <- c(
  "eGFR" = "Kidney",
  "CAD" = "Cardiovascular", "SBP" = "Cardiovascular", "DBP" = "Cardiovascular",
  "BMI" = "Metabolism", "T2DM" = "Metabolism", 
  "LDL" = "Lipids", "HDL" = "Lipids", "TG" = "Lipids"
)

combined_df <- combined_df %>%
  filter(Trait %in% trait_order) %>%
  mutate(
    Trait = factor(Trait, levels = trait_order),
    Domain = domain_map[as.character(Trait)]
  )

# Domain colors for facet strips
domain_colors <- c(
  "Kidney" = "#37AB78",
  "Cardiovascular" = "#E74C3C",
  "Metabolism" = "#3498DB",
  "Lipids" = "#9B59B6"
)

# -----------------------------------------------------------------------------
# 5. Create Stacked Manhattan Plot
# -----------------------------------------------------------------------------

# Calculate genome-wide significance threshold
gws_threshold <- -log10(5e-8)

# Top proteins for labeling (cross-trait, most significant per locus)
label_df <- combined_df %>%
  filter(is_cross_trait, tier == "Tier 1") %>%
  group_by(Gene) %>%
  slice_max(neglogP, n = 1, with_ties = FALSE) %>%
  ungroup()

# Create the plot
p <- ggplot(combined_df, aes(x = cumulative_pos, y = neglogP)) +
  
  # Alternating chromosome background shading
  annotate("rect",
    xmin = chr_offsets[chr_order[c(TRUE, FALSE)]],
    xmax = chr_offsets[chr_order[c(TRUE, FALSE)]] + chr_lengths[chr_order[c(TRUE, FALSE)]],
    ymin = -Inf, ymax = Inf,
    fill = "grey95", alpha = 0.5
  ) +
  
  # Genome-wide significance line
  geom_hline(yintercept = gws_threshold, linetype = "dashed", color = "red", linewidth = 0.3) +
  
  # Points for all proteins
  geom_point(
    aes(color = as.numeric(Chr) %% 2 == 0, size = tier == "Tier 1"),
    alpha = 0.7
  ) +
  
  # Highlight cross-trait proteins
  geom_point(
    data = combined_df %>% filter(is_cross_trait, tier == "Tier 1"),
    aes(color = NULL),
    color = "#E74C3C", size = 2.5, shape = 18, alpha = 0.9
  ) +
  
  # Labels for key cross-trait proteins
  geom_text_repel(
    data = label_df,
    aes(label = Gene),
    size = 2.5, fontface = "italic",
    max.overlaps = 20,
    box.padding = 0.3,
    segment.size = 0.2,
    segment.color = "grey60"
  ) +
  
  # Facet by trait
  facet_grid(Trait ~ ., scales = "free_y", space = "fixed") +
  
  # Scales
  scale_x_continuous(
    breaks = chr_midpoints$mid,
    labels = chr_midpoints$Chr,
    expand = expansion(mult = 0.01)
  ) +
  scale_color_manual(values = c("grey40", "grey70"), guide = "none") +
  scale_size_manual(values = c("FALSE" = 1, "TRUE" = 2), guide = "none") +
  
  # Labels
  labs(
    x = "Chromosome",
    y = expression(-log[10](italic(P)[SMR]))
  ) +
  
  # Theme
  theme_minimal(base_size = 11) +
  theme(
    strip.text.y = element_text(size = 10, face = "bold", angle = 0, hjust = 0),
    strip.background = element_rect(fill = "grey95", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_line(color = "grey90", linewidth = 0.2),
    panel.spacing.y = unit(0.3, "lines"),
    axis.text.x = element_text(size = 8),
    axis.text.y = element_text(size = 7),
    plot.margin = margin(10, 15, 10, 10)
  )

# -----------------------------------------------------------------------------
# 6. Save Output
# -----------------------------------------------------------------------------

out_dir <- "/path/to/data/ukb_analysis/figure5"

ggsave(
  file.path(out_dir, "stacked_manhattan_proteins.png"),
  p, width = 14, height = 10, dpi = 300
)

ggsave(
  file.path(out_dir, "stacked_manhattan_proteins.pdf"),
  p, width = 14, height = 10
)

cat("\nPlot saved to:\n")
cat(" ", file.path(out_dir, "stacked_manhattan_proteins.png"), "\n")
cat(" ", file.path(out_dir, "stacked_manhattan_proteins.pdf"), "\n")

# -----------------------------------------------------------------------------
# 7. Summary Statistics
# -----------------------------------------------------------------------------

cat("\n=== Summary ===\n")
cat("Total protein-trait pairs:", nrow(combined_df), "\n")
cat("Unique proteins:", n_distinct(combined_df$Gene), "\n")
cat("Tier 1 (HEIDI pass):", sum(combined_df$tier == "Tier 1"), "\n")
cat("Cross-trait proteins:", length(cross_trait_proteins), "\n")

# Proteins by trait
cat("\nProteins per trait:\n")
combined_df %>%
  group_by(Trait) %>%
  summarize(
    total = n(),
    tier1 = sum(tier == "Tier 1"),
    .groups = "drop"
  ) %>%
  print()
