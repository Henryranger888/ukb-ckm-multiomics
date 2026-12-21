# Figure 5B: Domain-Decomposed Hub Score - Multi-Trait Proteins
# Formula: Hub = 2*DD + 2*TD + SS + 0.2*EE
# SS = log(1+S_Kidney) + log(1+S_Glycemic) + log(1+S_BP) + 0.25*log(1+S_Lipid)
# No hard cap on S, just log transformation with Lipid downweighted

library(ggplot2)
library(dplyr)

script <- if (sys.nframe()) {
  sys.frame(1)$ofile
} else {
  sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
}
source(file.path(dirname(normalizePath(script)), "..", "hub_scores.R"))
args <- commandArgs(trailingOnly = TRUE)
setwd(if (length(args)) args[[1]] else "/path/to/data/ukb_analysis")

# ====================
# HUB SCORES AND DOMAIN CONTRIBUTIONS
# ====================
links <- read_hub_links("comprehensive_summary/tier3_heidi_pass.csv")
hubs <- compute_hubs(links)
hub_df <- hubs$scores
plot_data <- hubs$contributions

cat("Multi-trait proteins:", nrow(hub_df), "\n")
print(hub_df)

# ====================
# BUILD PLOT
# ====================
plot_df <- plot_data %>%
  left_join(hub_df %>% select(protein, Hub), by = "protein") %>%
  mutate(
    protein = factor(protein, levels = rev(hub_df$protein)),
    domain = factor(domain, levels = c("Kidney", "Metabolic", "Cardiovascular"))
  )

domain_colors <- c("Kidney" = "#27AE60", "Metabolic" = "#3498DB", "Cardiovascular" = "#E74C3C")

p <- ggplot(plot_df, aes(x = Hub_dom, y = protein, fill = domain)) +
  geom_bar(stat = "identity", position = position_stack(reverse = TRUE),
           width = 0.7, color = "white", linewidth = 0.2) +
  scale_fill_manual(values = domain_colors, name = "Domain", drop = FALSE) +
  theme_classic(base_family = "Helvetica", base_size = 11) +
  theme(
    axis.text.y = element_text(face = "bold", size = 9, color = "grey20"),
    axis.text.x = element_text(size = 9, color = "grey30"),
    axis.title.x = element_text(size = 10, margin = margin(t = 8)),
    axis.title.y = element_blank(),
    axis.line = element_line(color = "grey50", linewidth = 0.3),
    plot.title = element_text(size = 11, face = "bold", margin = margin(b = 4)),
    plot.subtitle = element_text(size = 9, color = "grey40", margin = margin(b = 8)),
    legend.position = "bottom",
    plot.margin = margin(15, 15, 10, 10)
  ) +
  labs(
    title = NULL,
    subtitle = NULL,
    x = "Hub score (domain contribution)"
  ) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  guides(fill = guide_legend(nrow = 1))

# ====================
# SAVE
# ====================
dir.create("figure5", showWarnings = FALSE)
pdf("figure5/figure5B.pdf", width = 7, height = 5.5); print(p); dev.off()
png("figure5/figure5B.png", width = 7, height = 5.5, units = "in", res = 600); print(p); dev.off()
write.csv(hub_df, "figure5/hub_scores_multi_trait.csv", row.names = FALSE)

cat("\nSaved: figure5/figure5B.pdf, figure5B.png, hub_scores_multi_trait.csv\n")
