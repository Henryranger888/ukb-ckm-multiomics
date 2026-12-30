# Figure 7. Representative colocalization lead for each Tier 1 protein–trait pair.
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(tidyr)
  library(purrr)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("Supply the assembled tables directory.")
setwd(args[1])
dir.create("figure7", showWarnings = FALSE)
input <- read.csv("tier1.csv", stringsAsFactors = FALSE) %>%
  filter(omic_type == "proteomics")
stopifnot(nrow(input) > 0, !anyDuplicated(input[c("feature", "trait")]),
          all(input$chrom %in% 1:22), all(input$pos > 0), all(input$tier == 1),
          all(input$heidi_p > 0.01), all(input$smr_p > 0 & input$smr_p < .05))
tier1_df <- input %>%
  transmute(Trait = trait, Gene = feature, neglogP = -log10(smr_p),
            Chr = as.character(chrom), Pos = pos)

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
  "Metabolic" = "#3498DB"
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
# Single guide per hub, at the locus with the smallest SMR P.
hub_lines <- key_loci
# Keep true symbol positions. Separate the print labels only, preserving order.
spread_labels <- function(x,delta) {
  a <- seq_along(x)*delta
  stats::isoreg(seq_along(x),x-a)$yf+a
}
chr_data <- chr_data %>% mutate(label_x=spread_labels(mid,69))
key_loci <- key_loci %>% arrange(cumulative_pos) %>% mutate(label_x=spread_labels(cumulative_pos,93),label_x=pmax(label_x,35+93*(row_number()-1)))
stopifnot(nrow(plot_df)==91,nrow(key_loci)==13, n_distinct(plot_df$Trait)==9)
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

  # Chromosome labels. Repelled along x: at 2x font the short chromosomes
  # (19-22, down to 47 Mb) are narrower than their own number, so fixed
  # placement collides. No leader lines - they only shift a little.
  geom_segment(
    data = key_loci, aes(x = cumulative_pos, xend = cumulative_pos,
    y = ideogram_y - chr_height/2, yend = ideogram_y - .47),
    color = "grey50", linewidth = 0.6, linetype = "dotted") +
  geom_text(
    data=chr_data, aes(x=label_x, y=ideogram_y - .8, label=Chr),
    size=8.65, fontface="bold", color="grey30") +
  geom_segment(
    data = key_loci, aes(x = cumulative_pos, xend = label_x,
    y = ideogram_y - 1.09, yend = ideogram_y - 1.57),
    color = "grey50", linewidth = 0.75, linetype = "dotted") +
  geom_text(
    data=key_loci, aes(x=label_x,y=ideogram_y-1.77,label=Gene),
    size=10.7, angle=45, hjust=1, fontface="bold.italic", color="black") +

  scale_color_manual(values = domain_colors, name = "Domain") +
  scale_size_continuous(
    range = c(1.5, 8),
    breaks = c(10, 50, 100),
    labels = c("10", "50", "100"),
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
  theme_minimal(base_size = 44) +
  theme(
    axis.text.y = element_text(size = 40, face = "bold"),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.y = element_text(size = 44, face = "bold", margin = margin(r = 15)),
    # The 45-degree gene labels are drawn inside the panel (clip = "off") and hang
    # below its lower edge, so the x title needs clearance or it sits on top of them.
    axis.title.x = element_text(size = 44, margin = margin(t = 110)),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_line(color = "grey95", linewidth = 0.3),
    legend.position = "right",
    plot.margin = margin(10, 15, 30, 10)
  ) +
  coord_cartesian(clip = "off") +
  guides(color = guide_legend(override.aes = list(size = 4)),
         size = guide_legend(override.aes = list(color = "grey50")))

# -----------------------------------------------------------------------------
if (Sys.info()[["sysname"]]=="Darwin") {
  quartz(type="pdf", file="figure7/figure7_phenogram_style.pdf", width=28, height=14, bg="white")
} else {cairo_pdf("figure7/figure7_phenogram_style.pdf",width=28,height=14)}
print(p)
dev.off()

# Render from the same vector master for exact label alignment (Poppler).
if (nzchar(Sys.which("pdftoppm"))) {
  stopifnot(system2("pdftoppm",c("-singlefile","-png","-r","275","figure7/figure7_phenogram_style.pdf","figure7/figure7_phenogram_style"))==0)
}
