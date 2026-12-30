# Figure 6B. Protein–trait SMR associations by HEIDI result.
# Usage: Rscript figure_6.R /path/to/data/ukb_analysis
# Use the assembled table or the standalone tier builder with HEIDI P > 0.01.

library(dplyr)
library(ggplot2)

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args)) args[[1]] else "."
input <- file.path(root, "lead_evidence.csv")
if (!file.exists(input)) input <- file.path(root, "comprehensive_summary", "lead_evidence.csv")
leads <- read.csv(input)

trait_domain <- c(
  eGFR = "Kidney",
  CAD = "Cardiovascular", SBP = "Cardiovascular", DBP = "Cardiovascular",
  BMI = "Metabolic", T2DM = "Metabolic", LDL = "Metabolic",
  HDL = "Metabolic", TG = "Metabolic"
)
domain_color <- c(Kidney = "#37AB78", Cardiovascular = "#F94141", Metabolic = "#589FF3")
traits <- names(trait_domain)

# Tiers 1 and 2 require colocalization and clinical q < 0.05. For eGFR,
# either eGFR slope or kidney events can supply the clinical evidence.
# Prefer a passing lead, then the smallest SMR P within that class.
cells <- leads %>%
  filter(omic_type == "proteomics", tier %in% c(1, 2),
         smr_p < 0.05, !is.na(heidi_p)) %>%
  arrange(tier, smr_p, desc(pp_h4), chrom, pos) %>%
  distinct(feature, trait, .keep_all = TRUE) %>%
  transmute(protein = feature, trait, domain = trait_domain[trait],
            smr_p, heidi_pass = tier == 1, strength = pmin(-log10(smr_p), 50))

# Only Tier 1 links determine which proteins appear, their order and hub labels.
proteins <- cells %>%
  filter(heidi_pass) %>%
  group_by(protein) %>%
  summarise(n_traits = n(), best_p = min(smr_p), n_domains = n_distinct(domain),
            first_domain = first(domain), .groups = "drop") %>%
  mutate(breadth = if_else(n_domains == 1, match(first_domain, names(domain_color)),
                           n_domains + 2L)) %>%
  arrange(breadth, n_traits, best_p, protein)

if (!nrow(proteins)) stop("No Tier 1 protein associations found.")
cells <- filter(cells, protein %in% proteins$protein)
message(nrow(proteins), " proteins, ", sum(proteins$n_traits > 1), " multi-trait, ",
        sum(cells$heidi_pass), " HEIDI pass, ", sum(!cells$heidi_pass), " HEIDI fail")

tiles <- expand.grid(protein = proteins$protein, trait = traits, stringsAsFactors = FALSE) %>%
  left_join(cells, by = c("protein", "trait")) %>%
  mutate(protein = factor(protein, levels = proteins$protein),
         trait = factor(trait, levels = rev(traits)))

labels <- proteins %>%
  mutate(x = row_number(),
         label = vapply(strsplit(protein, ""), paste, character(1), collapse = "\n"))
row_labels <- data.frame(trait = factor(traits, levels = rev(traits)))
label_width <- 3.6
label_x <- 0.5 - 0.15 - label_width / 2

smr_scale <- function(title, low, high, order) {
  scale_fill_gradient(name = title, low = low, high = high, limits = c(0, 50),
                      breaks = c(0, 20, 40), na.value = "#F5F5F5",
                      guide = guide_colourbar(display = "rectangles", order = order))
}

p <- ggplot(tiles, aes(protein, trait)) +
  geom_tile(fill = "#F5F5F5", color = "white", linewidth = 0.3) +
  geom_tile(data = filter(tiles, heidi_pass), aes(fill = strength),
            color = "white", linewidth = 0.3) +
  smr_scale("HEIDI Pass", "#FCBBA1", "#A50F15", 2) +
  ggnewscale::new_scale_fill() +
  geom_tile(data = filter(tiles, !heidi_pass), aes(fill = strength),
            color = "white", linewidth = 0.3) +
  smr_scale("HEIDI Fail", "#EDF2F6", "#A2BCD6", 1) +
  geom_tile(data = row_labels, aes(x = label_x, y = trait),
            fill = domain_color[trait_domain], width = label_width, height = 0.9,
            color = "white", linewidth = 0.3, inherit.aes = FALSE) +
  geom_text(data = row_labels, aes(x = label_x, y = trait, label = trait),
            color = "white", size = 6, fontface = "bold", family = "Helvetica",
            inherit.aes = FALSE) +
  geom_text(data = filter(labels, n_traits == 1), aes(x = x, y = 0.42, label = label),
            vjust = 1, lineheight = 0.72, size = 6.6, color = "grey30",
            family = "Helvetica", inherit.aes = FALSE) +
  geom_text(data = filter(labels, n_traits > 1), aes(x = x, y = 0.42, label = label),
            vjust = 1, lineheight = 0.72, size = 6.6, color = "#C62828",
            family = "Helvetica", fontface = "bold", inherit.aes = FALSE) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 20) +
  theme(
    text = element_text(family = "Helvetica"),
    axis.text = element_blank(), axis.ticks = element_blank(),
    axis.ticks.length = unit(0, "pt"), panel.grid = element_blank(),
    legend.title = element_text(size = 18, face = "bold"),
    legend.text = element_text(size = 15),
    legend.key.height = unit(10, "mm"), legend.key.width = unit(6, "mm"),
    plot.margin = margin(30, 20, 22, 20)
  ) +
  coord_cartesian(clip = "off",
                  xlim = c(label_x - label_width / 2 - 0.5, nrow(proteins) + 0.8),
                  ylim = c(-2.6, length(traits) + 0.7))

out <- file.path(root, "forest_plots")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
width <- max(10, min(28, 3.5 + nrow(proteins) * 0.3))
# Embed Helvetica on macOS and use the standard PDF device elsewhere.
pdf_device <- if (capabilities("aqua")) {
  function(filename, ...) grDevices::quartz(file = filename, type = "pdf",
                                            family = "Helvetica", ...)
} else {
  grDevices::pdf
}
ggsave(file.path(out, "Fig6B_heatmap.pdf"), p, device = pdf_device,
       width = width, height = 9, bg = "white")
ggsave(file.path(out, "Fig6B_heatmap.png"), p, width = width, height = 9,
       dpi = 600, bg = "white")
