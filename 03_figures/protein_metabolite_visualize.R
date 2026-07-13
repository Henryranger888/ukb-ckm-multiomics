################################################################################
#  VISUALIZATION SCRIPT v2 — Official metabolite_tag groups, no protein clustering
#  Uses ragg::agg_png() for Cairo-free rendering
################################################################################

library(data.table)
library(tidyverse)
library(ComplexHeatmap)
library(circlize)
library(igraph)
library(corrplot)
library(grid)
library(ragg)
library(readxl)

set.seed(2024)

OUT_DIR <- "/path/to/data/ukb_analysis/correlation_results"

cat("=== Loading saved correlation results ===\n")
cor_matrix <- readRDS(file.path(OUT_DIR, "protein_metabolite_cor_matrix.rds"))
p_matrix   <- readRDS(file.path(OUT_DIR, "protein_metabolite_p_matrix.rds"))
fdr_matrix <- readRDS(file.path(OUT_DIR, "protein_metabolite_fdr_matrix.rds"))

n_samples <- 43190
n_tests   <- nrow(cor_matrix) * ncol(cor_matrix)
bonf_threshold <- 0.05 / n_tests
n_bonf <- sum(p_matrix < bonf_threshold, na.rm = TRUE)
n_fdr  <- sum(fdr_matrix < 0.05, na.rm = TRUE)

cat(sprintf("  Matrix: %d proteins × %d metabolites\n",
            nrow(cor_matrix), ncol(cor_matrix)))
cat(sprintf("  Significant (FDR<0.05): %d / %d\n", n_fdr, n_tests))

# ==============================================================================
# LOAD OFFICIAL METABOLITE GROUPING
# ==============================================================================

cat("\n[Step A] Loading official metabolite_tag grouping...\n")
met_tag <- read_excel("/path/to/data/ukb_downloads/metabolite_tag.xlsx")
met_tag <- met_tag %>% select(Biomarker, Group)

# Match to our correlation matrix columns
met_in_matrix <- data.frame(
  metabolite = colnames(cor_matrix),
  stringsAsFactors = FALSE
)
met_in_matrix <- met_in_matrix %>%
  left_join(met_tag, by = c("metabolite" = "Biomarker"))

# Check for unmatched
n_unmatched <- sum(is.na(met_in_matrix$Group))
if (n_unmatched > 0) {
  cat(sprintf("  WARNING: %d metabolites not matched in metabolite_tag\n", n_unmatched))
  met_in_matrix$Group[is.na(met_in_matrix$Group)] <- "Unknown"
}

cat("  Group distribution:\n")
print(table(met_in_matrix$Group))

# ==============================================================================
# FILTER & ORDER
# ==============================================================================

sig_mask  <- fdr_matrix < 0.05 & abs(cor_matrix) > 0.05
keep_rows <- rowSums(sig_mask) >= 1
cor_filtered <- cor_matrix[keep_rows, ]
cat(sprintf("\n  Proteins with >=1 sig pair: %d\n", sum(keep_rows)))

# Define group order (logical biochemical ordering)
group_order <- c(
  "Lipoprotein subclasses",
  "Lipoprotein particle concentrations",
  "Lipoprotein particle sizes",
  "Cholesterol",
  "Cholesteryl esters",
  "Free cholesterol",
  "Triglycerides",
  "Total lipids",
  "Phospholipids",
  "Other lipids",
  "Apolipoproteins",
  "Fatty acids",
  "Amino acids",
  "Glycolysis related metabolites",
  "Ketone bodies",
  "Inflammation",
  "Fluid balance",
  "Relative lipid concentrations",
  "Relative cholesterol concentrations",
  "Relative lipoprotein lipid concentrations",
  "Relative lipoprotein cholesterol concentrations"
)

# Ensure ordering
met_in_matrix$Group <- factor(met_in_matrix$Group, levels = group_order)
met_order <- order(met_in_matrix$Group)
cor_ordered <- cor_filtered[, met_order]
met_annotation_ordered <- met_in_matrix[met_order, ]

# ==============================================================================
# COLOR SCHEME — one per group
# ==============================================================================

group_colors <- c(
  "Lipoprotein subclasses"          = "#E41A1C",
  "Lipoprotein particle concentrations" = "#D73027",
  "Lipoprotein particle sizes"      = "#E7298A",
  "Cholesterol"                      = "#FF7F00",
  "Cholesteryl esters"              = "#FDBF6F",
  "Free cholesterol"                = "#FDB462",
  "Triglycerides"                    = "#A65628",
  "Total lipids"                     = "#B15928",
  "Phospholipids"                    = "#66A61E",
  "Other lipids"                     = "#B2DF8A",
  "Apolipoproteins"                  = "#984EA3",
  "Fatty acids"                      = "#F781BF",
  "Amino acids"                      = "#377EB8",
  "Glycolysis related metabolites"  = "#FFFF33",
  "Ketone bodies"                    = "#A6CEE3",
  "Inflammation"                     = "#FB9A99",
  "Fluid balance"                    = "#B3B3B3",
  "Relative lipid concentrations"   = "#CAB2D6",
  "Relative cholesterol concentrations" = "#FFED6F",
  "Relative lipoprotein lipid concentrations" = "#BC80BD",
  "Relative lipoprotein cholesterol concentrations" = "#CCEBC5"
)

top_ha <- HeatmapAnnotation(
  Group = met_annotation_ordered$Group,
  col = list(Group = group_colors),
  annotation_name_side = "left",
  show_legend = TRUE,
  annotation_legend_param = list(
    title = "Metabolite Group",
    title_gp = gpar(fontsize = 10, fontface = "bold"),
    labels_gp = gpar(fontsize = 7),
    ncol = 1
  )
)

col_fun <- colorRamp2(
  c(-1, -0.5, 0, 0.5, 1),
  c("#2166AC", "#92C5DE", "white", "#F4A582", "#B2182B")
)

# ==============================================================================
# HEATMAP 1: Class-ordered metabolites, NO protein clustering
# ==============================================================================
cat("\n[Plot 1] Heatmap (official groups, no protein clustering)...\n")
agg_png(file.path(OUT_DIR, "protein_metabolite_heatmap.png"),
        width = 2400, height = 1800, res = 150)
ht <- Heatmap(
  cor_ordered,
  name = "Pearson r",
  col = col_fun,
  cluster_rows = FALSE,
  show_row_names = FALSE,
  row_title = "Proteins",
  row_title_gp = gpar(fontsize = 12, fontface = "bold"),
  cluster_columns = FALSE,
  show_column_names = FALSE,
  column_title = "Metabolites",
  column_title_side = "bottom",
  column_title_gp = gpar(fontsize = 12, fontface = "bold"),
  top_annotation = top_ha,
  heatmap_legend_param = list(
    title = "Pearson r",
    title_gp = gpar(fontsize = 10, fontface = "bold"),
    labels_gp = gpar(fontsize = 8),
    legend_height = unit(4, "cm"),
    direction = "vertical"
  ),
  border = FALSE,
  use_raster = FALSE
)
draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right",
     padding = unit(c(10, 10, 10, 10), "mm"))
invisible(dev.off())
cat("  Saved: protein_metabolite_heatmap.png\n")

# ==============================================================================
# HEATMAP 2: Bi-clustered (column clustering within groups)
# ==============================================================================
cat("[Plot 2] Bi-clustered heatmap (no protein clustering)...\n")
agg_png(file.path(OUT_DIR, "protein_metabolite_heatmap_biclustered.png"),
        width = 2400, height = 1800, res = 150)
ht2 <- Heatmap(
  cor_filtered,
  name = "Pearson r",
  col = col_fun,
  cluster_rows = FALSE,
  show_row_names = FALSE,
  row_title = "Proteins",
  row_title_gp = gpar(fontsize = 12, fontface = "bold"),
  cluster_columns = TRUE,
  clustering_distance_columns = "euclidean",
  clustering_method_columns = "ward.D2",
  show_column_names = FALSE,
  column_title = "Metabolites",
  column_title_side = "bottom",
  column_title_gp = gpar(fontsize = 12, fontface = "bold"),
  border = FALSE,
  use_raster = FALSE
)
draw(ht2, padding = unit(c(10, 10, 10, 10), "mm"))
invisible(dev.off())
cat("  Saved: protein_metabolite_heatmap_biclustered.png\n")

# ==============================================================================
# HEATMAP 3: CKM Hub proteins (no protein clustering)
# ==============================================================================
cat("[Plot 3] Hub protein heatmap...\n")
hub_proteins_lower <- c(
  "gdf15", "tnfrsf1b", "wfdc2", "mmp7", "havcr1", "ctsb",
  "nppb", "lgals3", "tnni3",
  "lep", "il6", "fabp4", "rbp4", "inhbc", "inhbb",
  "tnfrsf1a", "tnf")
hub_idx <- which(rownames(cor_matrix) %in% hub_proteins_lower)
cat(sprintf("  Matched %d / %d hub proteins\n", length(hub_idx), length(hub_proteins_lower)))

if (length(hub_idx) > 3) {
  cor_hub <- cor_matrix[hub_idx, ]
  fdr_hub <- fdr_matrix[hub_idx, ]
  sig_label <- matrix("", nrow = nrow(cor_hub), ncol = ncol(cor_hub))
  sig_label[fdr_hub < 0.001] <- "***"
  sig_label[fdr_hub >= 0.001 & fdr_hub < 0.01] <- "**"
  sig_label[fdr_hub >= 0.01 & fdr_hub < 0.05] <- "*"

  # Use official grouping for hub columns
  hub_met_annot <- data.frame(metabolite = colnames(cor_hub), stringsAsFactors = FALSE) %>%
    left_join(met_tag, by = c("metabolite" = "Biomarker"))
  hub_met_annot$Group[is.na(hub_met_annot$Group)] <- "Unknown"
  hub_met_annot$Group <- factor(hub_met_annot$Group, levels = group_order)
  hub_met_order <- order(hub_met_annot$Group)

  cor_hub_ordered <- cor_hub[, hub_met_order]
  sig_label_ordered <- sig_label[, hub_met_order]
  hub_met_annot_ordered <- hub_met_annot[hub_met_order, ]

  top_ha_hub <- HeatmapAnnotation(
    Group = hub_met_annot_ordered$Group,
    col = list(Group = group_colors),
    annotation_name_side = "left", show_legend = TRUE,
    annotation_legend_param = list(
      title = "Metabolite Group",
      title_gp = gpar(fontsize = 10, fontface = "bold"),
      labels_gp = gpar(fontsize = 7)))

  agg_png(file.path(OUT_DIR, "hub_protein_metabolite_heatmap.png"),
          width = 3200, height = 1000, res = 150)
  ht3 <- Heatmap(
    cor_hub_ordered, name = "Pearson r", col = col_fun,
    cluster_rows = FALSE,
    show_row_names = TRUE,
    row_names_gp = gpar(fontsize = 10, fontface = "bold"),
    row_labels = toupper(rownames(cor_hub_ordered)),
    row_title = "Proteins",
    row_title_gp = gpar(fontsize = 12, fontface = "bold"),
    cluster_columns = FALSE,
    show_column_names = TRUE,
    column_names_gp = gpar(fontsize = 5), column_names_rot = 90,
    column_title = "Metabolites",
    column_title_side = "bottom",
    column_title_gp = gpar(fontsize = 12, fontface = "bold"),
    top_annotation = top_ha_hub,
    cell_fun = function(j, i, x, y, width, height, fill) {
      if (sig_label_ordered[i, j] != "")
        grid.text(sig_label_ordered[i, j], x, y,
                  gp = gpar(fontsize = 4, col = "black"))
    },
    border = FALSE)
  draw(ht3, padding = unit(c(10, 10, 10, 10), "mm"))
  invisible(dev.off())
  cat("  Saved: hub_protein_metabolite_heatmap.png\n")
}

# ==============================================================================
# NETWORK
# ==============================================================================
cat("\n[Plot 4] Network edges...\n")
edge_idx <- which(fdr_matrix < 0.05 & abs(cor_matrix) > 0.10, arr.ind = TRUE)
if (nrow(edge_idx) > 0) {
  edge_df <- data.frame(
    protein = rownames(cor_matrix)[edge_idx[, 1]],
    metabolite = colnames(cor_matrix)[edge_idx[, 2]],
    r = cor_matrix[edge_idx], abs_r = abs(cor_matrix[edge_idx]),
    fdr = fdr_matrix[edge_idx],
    direction = ifelse(cor_matrix[edge_idx] > 0, "positive", "negative"),
    stringsAsFactors = FALSE)

  # Add official metabolite group
  edge_df <- edge_df %>%
    left_join(met_tag, by = c("metabolite" = "Biomarker")) %>%
    rename(metabolite_group = Group)

  cat(sprintf("  Edges (FDR<0.05, |r|>0.10): %d\n", nrow(edge_df)))

  g <- graph_from_data_frame(edge_df[, c("protein", "metabolite")], directed = FALSE)
  V(g)$type <- V(g)$name %in% unique(edge_df$metabolite)
  protein_nodes <- V(g)[!V(g)$type]
  deg <- degree(g, v = protein_nodes)
  top_hubs <- sort(deg, decreasing = TRUE)[1:min(30, length(deg))]
  cat("  Top 30 hub proteins:\n")
  print(top_hubs)

  fwrite(edge_df, file.path(OUT_DIR, "protein_metabolite_network_edges.csv"))
  fwrite(data.frame(protein = names(top_hubs), degree = as.integer(top_hubs)),
         file.path(OUT_DIR, "hub_proteins_by_degree.csv"))
}

# ==============================================================================
# SUMMARY TABLES
# ==============================================================================
cat("\n[Plot 5] Summary tables...\n")
protein_summary <- data.frame(
  protein = rownames(cor_matrix),
  n_sig_metabolites_fdr05 = rowSums(fdr_matrix < 0.05),
  n_sig_metabolites_bonf = rowSums(p_matrix < bonf_threshold),
  mean_abs_r = rowMeans(abs(cor_matrix)),
  max_abs_r = apply(abs(cor_matrix), 1, max),
  top_metabolite = colnames(cor_matrix)[apply(abs(cor_matrix), 1, which.max)],
  stringsAsFactors = FALSE) %>% arrange(desc(n_sig_metabolites_fdr05))
fwrite(protein_summary, file.path(OUT_DIR, "protein_correlation_summary.csv"))

metabolite_summary <- data.frame(
  metabolite = colnames(cor_matrix),
  n_sig_proteins_fdr05 = colSums(fdr_matrix < 0.05),
  n_sig_proteins_bonf = colSums(p_matrix < bonf_threshold),
  mean_abs_r = colMeans(abs(cor_matrix)),
  max_abs_r = apply(abs(cor_matrix), 2, max),
  top_protein = rownames(cor_matrix)[apply(abs(cor_matrix), 2, which.max)],
  stringsAsFactors = FALSE
) %>%
  left_join(met_tag, by = c("metabolite" = "Biomarker")) %>%
  rename(group = Group) %>%
  arrange(desc(n_sig_proteins_fdr05))
fwrite(metabolite_summary, file.path(OUT_DIR, "metabolite_correlation_summary.csv"))

# ==============================================================================
# HISTOGRAM
# ==============================================================================
cat("[Plot 6] Correlation distribution...\n")
agg_png(file.path(OUT_DIR, "correlation_distribution.png"),
        width = 1200, height = 800, res = 150)
hist(as.vector(cor_matrix), breaks = 100,
     main = "Distribution of Protein\u2013Metabolite Correlations\n(INT-residualized, N = 43,190)",
     xlab = "Pearson r", ylab = "Frequency",
     col = "steelblue", border = "white")
abline(v = c(-0.1, 0.1), col = "red", lty = 2)
legend("topright",
       legend = c(sprintf("N pairs = %s", format(length(cor_matrix), big.mark = ",")),
                  sprintf("Sig (FDR<0.05) = %s", format(n_fdr, big.mark = ",")),
                  sprintf("Sig (Bonf) = %s", format(n_bonf, big.mark = ","))),
       bty = "n", cex = 0.9)
invisible(dev.off())

# ==============================================================================
# CORRPLOT — TOP 30 × TOP 50
# ==============================================================================
cat("[Plot 7] Corrplot top 30x50...\n")
top30 <- protein_summary$protein[1:min(30, nrow(protein_summary))]
top50 <- metabolite_summary$metabolite[1:min(50, nrow(metabolite_summary))]
cor_sub <- cor_matrix[top30, top50]
fdr_sub <- fdr_matrix[top30, top50]

agg_png(file.path(OUT_DIR, "corrplot_top30x50.png"),
        width = 2400, height = 1500, res = 150)
corrplot(cor_sub, method = "color", type = "full",
         tl.cex = 0.5, tl.col = "black", cl.cex = 0.7,
         col = colorRampPalette(c("#2166AC", "white", "#B2182B"))(200),
         is.corr = TRUE, p.mat = fdr_sub, sig.level = 0.05,
         insig = "blank",
         title = "Top 30 Proteins \u00d7 Top 50 Metabolites",
         mar = c(0, 0, 2, 0))
invisible(dev.off())

# ==============================================================================
cat("\n=== All visualizations complete ===\n")
cat("Output directory:", OUT_DIR, "\n")
for (f in sort(list.files(OUT_DIR))) cat(" ", f, "\n")
