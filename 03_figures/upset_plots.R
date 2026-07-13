# UpSet Plots with Group Annotations - Simple Metadata Approach
# Order by feature count, same color per group

library(ggplot2)
library(dplyr)
library(UpSetR)

setwd("/path/to/data/ukb_analysis")

tier3 <- read.csv("comprehensive_summary/tier3_heidi_pass.csv")
dir.create("upset_plots", showWarnings = FALSE)

# Group definitions
trait_groups <- data.frame(
  trait = c("eGFR", "CAD", "SBP", "DBP", "LDL", "HDL", "TG", "BMI", "T2DM"),
  Group = c("Kidney", "Cardiovascular", "Cardiovascular", "Cardiovascular", 
            "Metabolic", "Metabolic", "Metabolic", "Metabolic", "Metabolic"),
  stringsAsFactors = FALSE
)

group_colors <- c(
  "Kidney" = "#27AE60",
  "Cardiovascular" = "#E74C3C",
  "Metabolic" = "#3498DB"
)

prepare_upset_data <- function(data, omic_type_filter) {
  df <- data %>% filter(omic_type == omic_type_filter)
  features <- unique(df$feature)
  traits <- unique(df$trait)
  upset_df <- data.frame(feature = features)
  for (trait in traits) {
    trait_features <- df %>% filter(trait == !!trait) %>% pull(feature)
    upset_df[[trait]] <- as.integer(upset_df$feature %in% trait_features)
  }
  return(upset_df)
}

get_trait_order <- function(upset_df, traits) {
  counts <- sapply(traits, function(t) sum(upset_df[[t]]))
  traits[order(counts, decreasing = TRUE)]
}

# ==================== PROTEOMICS ====================
cat("Creating Proteomics UpSet plot...\n")

prot_df <- prepare_upset_data(tier3, "proteomics")
prot_traits <- names(prot_df)[names(prot_df) != "feature"]
prot_traits <- prot_traits[sapply(prot_traits, function(t) sum(prot_df[[t]]) > 0)]
prot_order <- get_trait_order(prot_df, prot_traits)

prot_colors <- sapply(prot_order, function(t) {
  grp <- trait_groups$Group[trait_groups$trait == t]
  group_colors[grp]
})

prot_metadata <- trait_groups %>% 
  filter(trait %in% prot_order) %>%
  mutate(trait = factor(trait, levels = prot_order)) %>%
  arrange(trait)

png("upset_plots/upset_proteomics_tier1.png", width = 14, height = 9, units = "in", res = 300)
upset(
  prot_df,
  sets = prot_order,
  keep.order = TRUE,
  order.by = "freq",
  decreasing = TRUE,
  mb.ratio = c(0.55, 0.45),
  number.angles = 0,
  text.scale = c(2.2, 1.8, 1.8, 1.5, 2.2, 1.6),
  mainbar.y.label = "Intersection Size",
  sets.x.label = "Features per Trait",
  main.bar.color = "#FFB300",
  sets.bar.color = prot_colors,
  matrix.color = "#2C3E50",
  point.size = 4,
  line.size = 1.2,
  set.metadata = list(
    data = prot_metadata,
    plots = list(
      list(
        type = "text",
        column = "Group",
        assign = length(prot_order) + 1,
        colors = c(
          "Kidney" = "#27AE60",
          "Cardiovascular" = "#E74C3C",
          "Metabolic" = "#3498DB"
        ),
        scale = 4.0
      )
    )
  )
)
dev.off()
cat("  Saved upset_proteomics_tier1.png\n")

# ==================== METABOLOMICS ====================
cat("\nCreating Metabolomics UpSet plot...\n")

meta_df <- prepare_upset_data(tier3, "metabolomics")
meta_traits <- names(meta_df)[names(meta_df) != "feature"]
meta_traits <- meta_traits[sapply(meta_traits, function(t) sum(meta_df[[t]]) > 0)]
meta_order <- get_trait_order(meta_df, meta_traits)

meta_colors <- sapply(meta_order, function(t) {
  grp <- trait_groups$Group[trait_groups$trait == t]
  group_colors[grp]
})

meta_metadata <- trait_groups %>% 
  filter(trait %in% meta_order) %>%
  mutate(trait = factor(trait, levels = meta_order)) %>%
  arrange(trait)

png("upset_plots/upset_metabolomics_tier1.png", width = 16, height = 9, units = "in", res = 300)
upset(
  meta_df,
  sets = meta_order,
  keep.order = TRUE,
  order.by = "freq",
  decreasing = TRUE,
  nintersects = 40,
  mb.ratio = c(0.55, 0.45),
  number.angles = 0,
  text.scale = c(2.2, 1.8, 1.8, 1.5, 2.2, 1.6),
  mainbar.y.label = "Intersection Size",
  sets.x.label = "Features per Trait",
  main.bar.color = "#FFB300",
  sets.bar.color = meta_colors,
  matrix.color = "#2C3E50",
  point.size = 4,
  line.size = 1.2,
  set.metadata = list(
    data = meta_metadata,
    plots = list(
      list(
        type = "text",
        column = "Group",
        assign = length(meta_order) + 1,
        colors = c(
          "Kidney" = "#27AE60",
          "Cardiovascular" = "#E74C3C",
          "Metabolic" = "#3498DB"
        ),
        scale = 4.0
      )
    )
  )
)
dev.off()
cat("  Saved upset_metabolomics_tier1.png\n")

cat("\nDone!\n")
