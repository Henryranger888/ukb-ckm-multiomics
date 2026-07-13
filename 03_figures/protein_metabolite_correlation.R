################################################################################
#
#  PROTEIN–METABOLITE CORRELATION MATRIX IN UK BIOBANK
#  ====================================================
#
#  Pipeline following best practices from:
#    - Benson et al., Cell Metabolism 2023 (Figure 2D)
#    - Pietzner et al., Nature Metabolism 2021
#    - Sun et al., Nature 2023
#
#  Input:  UKB Olink proteomics (KNN-imputed) + Nightingale NMR metabolomics
#  Output: Correlation matrix, heatmap, network, and tables
#
#  Date: 2026-02-22
#
################################################################################

# ==============================================================================
# 0. ENVIRONMENT SETUP
# ==============================================================================

library(data.table)
library(tidyverse)
library(ComplexHeatmap)
library(circlize)
library(igraph)
library(corrplot)

set.seed(2024)
cat("=== Protein-Metabolite Correlation Pipeline ===\n\n")

# --- Paths ---
BASE_DL   <- "/path/to/data/ukb_downloads"
BASE_AN   <- "/path/to/data/ukb_analysis"
EXPORTS   <- file.path(BASE_DL, "extracted_parquet", "exports")
OUT_DIR   <- file.path(BASE_AN, "correlation_results")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ==============================================================================
# 1. DATA LOADING
# ==============================================================================

cat("[Step 1] Loading data...\n")

# --- 1a. Olink proteomics (NPX, KNN-imputed, winsorized) ---
prot_file <- file.path(BASE_DL, "olink_proteomics_qc_2920.csv")
cat("  Loading proteomics:", prot_file, "\n")
protein_raw <- fread(prot_file, showProgress = TRUE)
cat(sprintf("  Proteomics loaded: %d participants × %d columns\n",
            nrow(protein_raw), ncol(protein_raw)))

# --- 1b. Nightingale NMR metabolomics (QC'd) ---
met_file <- file.path(BASE_DL, "nmr_biomarkers_qc_325.csv")
cat("  Loading metabolomics:", met_file, "\n")
metabolite_raw <- fread(met_file, showProgress = TRUE)
cat(sprintf("  Metabolomics loaded: %d rows × %d columns\n",
            nrow(metabolite_raw), ncol(metabolite_raw)))

# Filter to baseline visit only (visit_index == 0)
metabolite_raw <- metabolite_raw[visit_index == 0]
cat(sprintf("  Metabolomics after baseline filter: %d participants\n",
            nrow(metabolite_raw)))

# Drop visit_index and qc_corrected columns
drop_cols <- c("visit_index", "qc_corrected")
drop_cols <- intersect(drop_cols, names(metabolite_raw))
if (length(drop_cols) > 0) {
  metabolite_raw[, (drop_cols) := NULL]
}

# --- 1c. Covariates ---
cat("  Loading covariates...\n")
demo  <- fread(file.path(EXPORTS, "ukb_base_demographics.csv"),
               select = c("eid", "age_at_baseline", "sex", "smoking_status"))
bmi   <- fread(file.path(EXPORTS, "ukb_bmi.csv"),
               select = c("eid", "bmi_baseline"))
pcs   <- fread(file.path(EXPORTS, "ukb_genetic_pcs.csv"))

# Merge covariates
covariate_df <- Reduce(function(a, b) merge(a, b, by = "eid", all = FALSE),
                       list(demo, bmi, pcs))
cat(sprintf("  Covariates merged: %d participants\n", nrow(covariate_df)))

# --- 1d. Merge on overlapping participants ---
common_eids <- Reduce(intersect, list(
  protein_raw$eid,
  metabolite_raw$eid,
  covariate_df$eid
))
cat(sprintf("  Overlapping participants: %d\n", length(common_eids)))

protein_df    <- protein_raw[eid %in% common_eids]
metabolite_df <- metabolite_raw[eid %in% common_eids]
covariate_df  <- covariate_df[eid %in% common_eids]

setkey(protein_df, eid)
setkey(metabolite_df, eid)
setkey(covariate_df, eid)

# Free raw data
rm(protein_raw, metabolite_raw, demo, bmi, pcs)
gc()

# ==============================================================================
# 2. QUALITY CONTROL — SELECT ABSOLUTE CONCENTRATION METABOLITES
# ==============================================================================

cat("\n[Step 2] Quality control...\n")

# --- 2a. Define protein columns ---
protein_cols <- setdiff(names(protein_df), "eid")
cat(sprintf("  Proteins: %d\n", length(protein_cols)))

# --- 2b. Define metabolite columns (ALL 325 NMR biomarkers) ---
keep_metabolites <- setdiff(names(metabolite_df), "eid")
cat(sprintf("  Metabolites: %d\n", length(keep_metabolites)))

# --- 2c. Check missingness ---
prot_miss_pct <- mean(is.na(as.matrix(protein_df[, ..protein_cols]))) * 100
met_miss_pct  <- mean(is.na(as.matrix(metabolite_df[, ..keep_metabolites]))) * 100
cat(sprintf("  Protein missingness: %.2f%%\n", prot_miss_pct))
cat(sprintf("  Metabolite missingness: %.2f%%\n", met_miss_pct))

# ==============================================================================
# 3. IMPUTATION (half-minimum for residual NAs)
# ==============================================================================

cat("\n[Step 3] Imputation (half-minimum for residual NAs)...\n")

# --- 3a. Protein matrix ---
protein_mat <- as.matrix(protein_df[, ..protein_cols])
rownames(protein_mat) <- protein_df$eid

prot_na_before <- sum(is.na(protein_mat))
for (j in seq_len(ncol(protein_mat))) {
  na_idx <- is.na(protein_mat[, j])
  if (any(na_idx)) {
    min_val <- min(protein_mat[, j], na.rm = TRUE)
    protein_mat[na_idx, j] <- min_val / 2
  }
}
cat(sprintf("  Proteins: %d NAs imputed\n", prot_na_before))

# --- 3b. Metabolite matrix ---
metabolite_mat <- as.matrix(metabolite_df[, ..keep_metabolites])
rownames(metabolite_mat) <- metabolite_df$eid

met_na_before <- sum(is.na(metabolite_mat))
for (j in seq_len(ncol(metabolite_mat))) {
  na_idx <- is.na(metabolite_mat[, j])
  if (any(na_idx)) {
    min_val <- min(metabolite_mat[, j], na.rm = TRUE)
    metabolite_mat[na_idx, j] <- min_val / 2
  }
}
cat(sprintf("  Metabolites: %d NAs imputed\n", met_na_before))

cat(sprintf("  Final protein matrix: %d × %d\n",
            nrow(protein_mat), ncol(protein_mat)))
cat(sprintf("  Final metabolite matrix: %d × %d\n",
            nrow(metabolite_mat), ncol(metabolite_mat)))

# ==============================================================================
# 4. TRANSFORMATION — Rank-Based Inverse Normal Transformation (INT)
# ==============================================================================

cat("\n[Step 4] Inverse normal transformation...\n")

int_transform <- function(x) {
  r <- rank(x, na.last = "keep", ties.method = "average")
  qnorm((r - 0.5) / sum(!is.na(x)))
}

protein_int    <- apply(protein_mat, 2, int_transform)
metabolite_int <- apply(metabolite_mat, 2, int_transform)

rownames(protein_int)    <- rownames(protein_mat)
rownames(metabolite_int) <- rownames(metabolite_mat)

cat("  INT complete.\n")

# Free raw matrices
rm(protein_mat, metabolite_mat)
gc()

# ==============================================================================
# 5. COVARIATE RESIDUALIZATION
# ==============================================================================

cat("\n[Step 5] Covariate residualization...\n")

# Prepare covariate matrix (same order as omics matrices)
cov_ordered <- covariate_df[match(as.integer(rownames(protein_int)), eid)]

covs <- data.frame(
  age     = cov_ordered$age_at_baseline,
  sex     = factor(cov_ordered$sex),
  bmi     = cov_ordered$bmi_baseline,
  smoking = cov_ordered$smoking_status,
  pc1     = cov_ordered$pc1,
  pc2     = cov_ordered$pc2,
  pc3     = cov_ordered$pc3,
  pc4     = cov_ordered$pc4,
  pc5     = cov_ordered$pc5,
  pc6     = cov_ordered$pc6,
  pc7     = cov_ordered$pc7,
  pc8     = cov_ordered$pc8,
  pc9     = cov_ordered$pc9,
  pc10    = cov_ordered$pc10
)

# Remove rows with any NA in covariates
cov_complete <- complete.cases(covs)
cat(sprintf("  Participants with complete covariates: %d / %d\n",
            sum(cov_complete), length(cov_complete)))

protein_int    <- protein_int[cov_complete, ]
metabolite_int <- metabolite_int[cov_complete, ]
covs           <- covs[cov_complete, ]

# Residualize function
residualize <- function(y, covs_df) {
  df <- data.frame(y = y, covs_df)
  fit <- lm(y ~ ., data = df, na.action = na.exclude)
  residuals(fit)
}

cat("  Residualizing proteins")
protein_resid <- apply(protein_int, 2, function(col) {
  residualize(col, covs)
})
cat(" done.\n")

cat("  Residualizing metabolites")
metabolite_resid <- apply(metabolite_int, 2, function(col) {
  residualize(col, covs)
})
cat(" done.\n")

cat(sprintf("  Residualized: %d proteins × %d metabolites\n",
            ncol(protein_resid), ncol(metabolite_resid)))

# Free INT matrices
rm(protein_int, metabolite_int)
gc()

# ==============================================================================
# 6. OUTLIER HANDLING (Winsorization at ±5 SD)
# ==============================================================================

cat("\n[Step 6] Winsorization at ±5 SD...\n")

winsorize <- function(x, sd_cutoff = 5) {
  mu <- mean(x, na.rm = TRUE)
  s  <- sd(x, na.rm = TRUE)
  x[x > mu + sd_cutoff * s] <- mu + sd_cutoff * s
  x[x < mu - sd_cutoff * s] <- mu - sd_cutoff * s
  x
}

protein_final    <- apply(protein_resid, 2, winsorize)
metabolite_final <- apply(metabolite_resid, 2, winsorize)

rm(protein_resid, metabolite_resid)
gc()

# ==============================================================================
# 7. COMPUTE CORRELATION MATRIX
# ==============================================================================

cat("\n[Step 7] Computing correlation matrix...\n")

cor_matrix <- cor(protein_final, metabolite_final,
                  use = "pairwise.complete.obs",
                  method = "pearson")

cat(sprintf("  Correlation matrix dimensions: %d × %d\n",
            nrow(cor_matrix), ncol(cor_matrix)))
cat(sprintf("  Range of r: [%.4f, %.4f]\n", min(cor_matrix), max(cor_matrix)))
cat(sprintf("  Mean |r|: %.4f\n", mean(abs(cor_matrix))))

# --- 7b. P-values (t-test approximation) ---
n_samples <- nrow(protein_final)
t_matrix  <- cor_matrix * sqrt(n_samples - 2) / sqrt(1 - cor_matrix^2)
p_matrix  <- 2 * pt(-abs(t_matrix), df = n_samples - 2)

cat(sprintf("  N for p-value calculation: %d\n", n_samples))

# --- 7c. Multiple testing correction ---
n_tests <- nrow(cor_matrix) * ncol(cor_matrix)
bonf_threshold <- 0.05 / n_tests

p_vector   <- as.vector(p_matrix)
fdr_vector <- p.adjust(p_vector, method = "BH")
fdr_matrix <- matrix(fdr_vector, nrow = nrow(p_matrix),
                     dimnames = dimnames(p_matrix))

n_bonf <- sum(p_matrix < bonf_threshold, na.rm = TRUE)
n_fdr  <- sum(fdr_matrix < 0.05, na.rm = TRUE)
cat(sprintf("  Total tests: %d\n", n_tests))
cat(sprintf("  Bonferroni threshold: %.2e\n", bonf_threshold))
cat(sprintf("  Significant pairs (Bonferroni): %d\n", n_bonf))
cat(sprintf("  Significant pairs (FDR<0.05):   %d\n", n_fdr))

# ==============================================================================
# 8. SAVE CORRELATION RESULTS
# ==============================================================================

cat("\n[Step 8] Saving results...\n")

saveRDS(cor_matrix,  file.path(OUT_DIR, "protein_metabolite_cor_matrix.rds"))
saveRDS(p_matrix,    file.path(OUT_DIR, "protein_metabolite_p_matrix.rds"))
saveRDS(fdr_matrix,  file.path(OUT_DIR, "protein_metabolite_fdr_matrix.rds"))

# --- Long-format table of significant pairs ---
sig_pairs <- which(fdr_matrix < 0.05, arr.ind = TRUE)
if (nrow(sig_pairs) > 0) {
  results_df <- data.frame(
    protein     = rownames(cor_matrix)[sig_pairs[, 1]],
    metabolite  = colnames(cor_matrix)[sig_pairs[, 2]],
    r           = cor_matrix[sig_pairs],
    p_value     = p_matrix[sig_pairs],
    fdr         = fdr_matrix[sig_pairs],
    stringsAsFactors = FALSE
  ) %>% arrange(fdr, desc(abs(r)))

  fwrite(results_df, file.path(OUT_DIR, "protein_metabolite_significant_pairs.csv"))
  cat(sprintf("  Saved %d significant pairs to CSV.\n", nrow(results_df)))
} else {
  cat("  WARNING: No significant pairs found.\n")
}

# ==============================================================================
# 9. VISUALIZATION — CLUSTERED HEATMAP (Benson et al. style)
# ==============================================================================

cat("\n[Step 9] Generating heatmap...\n")

# --- 9a. Filter to proteins with ≥1 significant correlation (|r| > 0.05) ---
sig_mask  <- fdr_matrix < 0.05 & abs(cor_matrix) > 0.05
keep_rows <- rowSums(sig_mask) >= 1
cor_filtered <- cor_matrix[keep_rows, ]
cat(sprintf("  Proteins with ≥1 significant pair: %d / %d\n",
            sum(keep_rows), nrow(cor_matrix)))

# --- 9b. Metabolite annotation groups (Nightingale NMR) ---
metabolite_annotation <- data.frame(
  metabolite = colnames(cor_filtered),
  stringsAsFactors = FALSE
) %>%
  mutate(
    class = case_when(
      # Lipoprotein subclasses by size prefix
      grepl("^XXL_VLDL|^XL_VLDL|^L_VLDL|^M_VLDL|^S_VLDL|^XS_VLDL|^IDL",
            metabolite) ~ "VLDL/IDL",
      grepl("^L_LDL|^M_LDL|^S_LDL|^LDL", metabolite) ~ "LDL",
      grepl("^XL_HDL|^L_HDL|^M_HDL|^S_HDL|^HDL", metabolite) ~ "HDL",

      # Aggregate lipoproteins & clinical lipids
      grepl("^Total_|^VLDL_|^Remnant|^non_HDL|Clinical_LDL",
            metabolite) ~ "Total Lipids",

      # Apolipoproteins
      grepl("^Apo", metabolite) ~ "Apolipoproteins",

      # Sizes
      grepl("_size$", metabolite) ~ "LP Sizes",

      # Fatty acids
      grepl("Omega|MUFA|SFA|PUFA|^LA$|^DHA$|FA$|Unsaturation|^Total_FA",
            metabolite) ~ "Fatty Acids",

      # Amino acids & BCAA
      grepl("^Ala$|^Gln$|^Gly$|^His$|^Ile$|^Leu$|^Val$|^Phe$|^Tyr$|BCAA",
            metabolite) ~ "Amino Acids",

      # Glycolysis / energy
      grepl("Glucose|Lactate|Pyruvate|Citrate|Acetate|Acetone",
            metabolite) ~ "Glycolysis",

      # Ketone bodies
      grepl("Acetoacetate|bOHbutyrate", metabolite) ~ "Ketone Bodies",

      # Inflammation & other
      grepl("GlycA", metabolite) ~ "Inflammation",
      grepl("Albumin|Creatinine", metabolite) ~ "Clinical",

      # Phospholipids / sphingolipids
      grepl("Phosphoglyc|Cholines|Phosphatidylc|Sphingomyelins",
            metabolite) ~ "Phospholipids",

      TRUE ~ "Other"
    )
  )

# Order metabolites by class
class_order <- c("VLDL/IDL", "LDL", "HDL", "Total Lipids", "Apolipoproteins",
                 "LP Sizes", "Phospholipids", "Fatty Acids", "Amino Acids",
                 "Glycolysis", "Ketone Bodies", "Inflammation", "Clinical", "Other")

metabolite_annotation$class <- factor(metabolite_annotation$class,
                                      levels = class_order)
met_order   <- order(metabolite_annotation$class)
cor_ordered <- cor_filtered[, met_order]
metabolite_annotation <- metabolite_annotation[met_order, ]

# --- 9c. Color annotation ---
class_colors <- c(
  "VLDL/IDL"       = "#E41A1C",
  "LDL"            = "#FF7F00",
  "HDL"            = "#4DAF4A",
  "Total Lipids"   = "#A65628",
  "Apolipoproteins" = "#984EA3",
  "LP Sizes"       = "#E7298A",
  "Phospholipids"  = "#66A61E",
  "Fatty Acids"    = "#F781BF",
  "Amino Acids"    = "#377EB8",
  "Glycolysis"     = "#FFFF33",
  "Ketone Bodies"  = "#A6CEE3",
  "Inflammation"   = "#FB9A99",
  "Clinical"       = "#B3B3B3",
  "Other"          = "#999999"
)

top_ha <- HeatmapAnnotation(
  Class = metabolite_annotation$class,
  col = list(Class = class_colors),
  annotation_name_side = "left",
  show_legend = TRUE,
  annotation_legend_param = list(
    title = "Metabolite Class",
    title_gp = gpar(fontsize = 10, fontface = "bold"),
    labels_gp = gpar(fontsize = 8)
  )
)

# --- 9d. Color scale ---
col_fun <- colorRamp2(
  c(-0.4, -0.2, 0, 0.2, 0.4),
  c("#2166AC", "#92C5DE", "white", "#F4A582", "#B2182B")
)

# --- 9e. Generate Benson-style heatmap ---
pdf(file.path(OUT_DIR, "protein_metabolite_heatmap.pdf"),
    width = 18, height = 14)

ht <- Heatmap(
  cor_ordered,
  name = "Pearson r",
  col = col_fun,
  cluster_rows = TRUE,
  clustering_distance_rows = "euclidean",
  clustering_method_rows = "ward.D2",
  row_split = 8,
  row_title_gp = gpar(fontsize = 10),
  row_gap = unit(1, "mm"),
  show_row_names = FALSE,
  show_row_dend = TRUE,
  row_dend_width = unit(30, "mm"),
  cluster_columns = FALSE,
  column_split = metabolite_annotation$class,
  column_title_gp = gpar(fontsize = 8),
  column_gap = unit(1, "mm"),
  show_column_names = FALSE,
  top_annotation = top_ha,
  heatmap_legend_param = list(
    title = "Pearson r",
    title_gp = gpar(fontsize = 10, fontface = "bold"),
    labels_gp = gpar(fontsize = 8),
    legend_height = unit(4, "cm"),
    direction = "vertical"
  ),
  border = TRUE,
  use_raster = TRUE,
  raster_quality = 5
)

draw(ht,
     heatmap_legend_side = "right",
     annotation_legend_side = "right",
     padding = unit(c(10, 10, 10, 10), "mm"))

dev.off()
cat("  Benson-style heatmap saved.\n")

# ==============================================================================
# 10. PIETZNER-STYLE DOUBLE-CLUSTERED HEATMAP
# ==============================================================================

cat("\n[Step 10] Pietzner-style bi-clustered heatmap...\n")

pdf(file.path(OUT_DIR, "protein_metabolite_heatmap_biclustered.pdf"),
    width = 18, height = 14)

ht2 <- Heatmap(
  cor_filtered,
  name = "Pearson r",
  col = col_fun,
  cluster_rows = TRUE,
  clustering_distance_rows = "euclidean",
  clustering_method_rows = "ward.D2",
  row_split = 8,
  show_row_names = FALSE,
  cluster_columns = TRUE,
  clustering_distance_columns = "euclidean",
  clustering_method_columns = "ward.D2",
  column_split = 5,
  show_column_names = FALSE,
  border = TRUE,
  use_raster = TRUE,
  raster_quality = 5
)

draw(ht2, padding = unit(c(10, 10, 10, 10), "mm"))
dev.off()
cat("  Bi-clustered heatmap saved.\n")

# ==============================================================================
# 11. FOCUSED HEATMAP: CKM HUB PROTEINS
# ==============================================================================

cat("\n[Step 11] Focused heatmap for CKM hub proteins...\n")

# Genetically prioritized CKM hub proteins from the manuscript (lowercase for Olink IDs)
hub_proteins_lower <- c(
  # Kidney markers
  "gdf15", "tnfrsf1b", "wfdc2", "mmp7", "havcr1", "ctsb",
  # Cardiovascular
  "nppb", "lgals3", "tnni3",
  # Metabolic / cross-trait hubs
  "lep", "il6", "fabp4", "rbp4", "inhbc", "inhbb",
  # Inflammation
  "tnfrsf1a", "tnf"
)

hub_idx <- which(rownames(cor_matrix) %in% hub_proteins_lower)
cat(sprintf("  Matched %d / %d hub proteins\n", length(hub_idx), length(hub_proteins_lower)))

if (length(hub_idx) > 3) {
  cor_hub <- cor_matrix[hub_idx, ]
  fdr_hub <- fdr_matrix[hub_idx, ]

  # Significance asterisks
  sig_label <- matrix("", nrow = nrow(cor_hub), ncol = ncol(cor_hub))
  sig_label[fdr_hub < 0.001] <- "***"
  sig_label[fdr_hub >= 0.001 & fdr_hub < 0.01]  <- "**"
  sig_label[fdr_hub >= 0.01  & fdr_hub < 0.05]  <- "*"

  # Reorder metabolites by class
  cor_hub_ordered <- cor_hub[, met_order]

  pdf(file.path(OUT_DIR, "hub_protein_metabolite_heatmap.pdf"),
      width = 22, height = 8)

  ht3 <- Heatmap(
    cor_hub_ordered,
    name = "Pearson r",
    col = col_fun,
    cluster_rows = TRUE,
    clustering_method_rows = "ward.D2",
    show_row_names = TRUE,
    row_names_gp = gpar(fontsize = 10, fontface = "bold"),
    row_labels = toupper(rownames(cor_hub_ordered)),
    cluster_columns = FALSE,
    column_split = metabolite_annotation$class,
    show_column_names = TRUE,
    column_names_gp = gpar(fontsize = 6),
    column_names_rot = 90,
    top_annotation = top_ha,
    cell_fun = function(j, i, x, y, width, height, fill) {
      lbl <- sig_label[i, match(colnames(cor_hub_ordered)[j],
                                colnames(cor_hub))]
      if (!is.na(lbl) && lbl != "") {
        grid.text(lbl, x, y, gp = gpar(fontsize = 5, col = "black"))
      }
    },
    border = TRUE
  )

  draw(ht3, padding = unit(c(10, 10, 10, 10), "mm"))
  dev.off()
  cat("  Hub protein heatmap saved.\n")
}

# ==============================================================================
# 12. BIPARTITE NETWORK
# ==============================================================================

cat("\n[Step 12] Building bipartite protein-metabolite network...\n")

edge_idx <- which(fdr_matrix < 0.05 & abs(cor_matrix) > 0.10, arr.ind = TRUE)

if (nrow(edge_idx) > 0) {
  edge_df <- data.frame(
    protein    = rownames(cor_matrix)[edge_idx[, 1]],
    metabolite = colnames(cor_matrix)[edge_idx[, 2]],
    r          = cor_matrix[edge_idx],
    abs_r      = abs(cor_matrix[edge_idx]),
    fdr        = fdr_matrix[edge_idx],
    direction  = ifelse(cor_matrix[edge_idx] > 0, "positive", "negative"),
    stringsAsFactors = FALSE
  )

  cat(sprintf("  Network edges (FDR<0.05, |r|>0.10): %d\n", nrow(edge_df)))

  g <- graph_from_data_frame(edge_df[, c("protein", "metabolite")],
                             directed = FALSE)
  V(g)$type   <- V(g)$name %in% unique(edge_df$metabolite)
  E(g)$weight <- edge_df$abs_r
  E(g)$sign   <- edge_df$direction

  # Hub proteins by degree
  protein_nodes  <- V(g)[!V(g)$type]
  degree_scores  <- degree(g, v = protein_nodes)
  top_hubs       <- sort(degree_scores, decreasing = TRUE)[1:min(30, length(degree_scores))]

  cat("  Top 30 hub proteins by metabolite connectivity:\n")
  print(top_hubs)

  fwrite(edge_df, file.path(OUT_DIR, "protein_metabolite_network_edges.csv"))

  hub_df <- data.frame(
    protein = names(top_hubs),
    degree  = as.integer(top_hubs)
  )
  fwrite(hub_df, file.path(OUT_DIR, "hub_proteins_by_degree.csv"))
  cat("  Network files saved.\n")
}

# ==============================================================================
# 13. SUPPLEMENTARY OUTPUTS
# ==============================================================================

cat("\n[Step 13] Generating supplementary outputs...\n")

# --- 13a. Per-protein summary ---
protein_summary <- data.frame(
  protein                 = rownames(cor_matrix),
  n_sig_metabolites_fdr05 = rowSums(fdr_matrix < 0.05),
  n_sig_metabolites_bonf  = rowSums(p_matrix < bonf_threshold),
  mean_abs_r              = rowMeans(abs(cor_matrix)),
  max_abs_r               = apply(abs(cor_matrix), 1, max),
  top_metabolite          = colnames(cor_matrix)[apply(abs(cor_matrix), 1, which.max)],
  stringsAsFactors = FALSE
) %>% arrange(desc(n_sig_metabolites_fdr05))

fwrite(protein_summary, file.path(OUT_DIR, "protein_correlation_summary.csv"))

# --- 13b. Per-metabolite summary ---
metabolite_summary <- data.frame(
  metabolite             = colnames(cor_matrix),
  n_sig_proteins_fdr05   = colSums(fdr_matrix < 0.05),
  n_sig_proteins_bonf    = colSums(p_matrix < bonf_threshold),
  mean_abs_r             = colMeans(abs(cor_matrix)),
  max_abs_r              = apply(abs(cor_matrix), 2, max),
  top_protein            = rownames(cor_matrix)[apply(abs(cor_matrix), 2, which.max)],
  stringsAsFactors = FALSE
) %>% arrange(desc(n_sig_proteins_fdr05))

fwrite(metabolite_summary, file.path(OUT_DIR, "metabolite_correlation_summary.csv"))

# --- 13c. Correlation distribution histogram ---
pdf(file.path(OUT_DIR, "correlation_distribution.pdf"), width = 8, height = 6)
hist(as.vector(cor_matrix),
     breaks = 100,
     main = "Distribution of Protein-Metabolite Correlations",
     xlab = "Pearson r",
     ylab = "Frequency",
     col = "steelblue",
     border = "white")
abline(v = c(-0.1, 0.1), col = "red", lty = 2)
legend("topright",
       legend = c(sprintf("N pairs = %s", format(length(cor_matrix), big.mark = ",")),
                  sprintf("Sig (FDR<0.05) = %s", format(n_fdr, big.mark = ",")),
                  sprintf("Sig (Bonf) = %s", format(n_bonf, big.mark = ","))),
       bty = "n", cex = 0.9)
dev.off()

# ==============================================================================
# 14. CORRPLOT — TOP 30 PROTEINS × TOP 50 METABOLITES
# ==============================================================================

cat("\n[Step 14] Quick corrplot for top proteins...\n")

top30_proteins    <- protein_summary$protein[1:min(30, nrow(protein_summary))]
top50_metabolites <- metabolite_summary$metabolite[1:min(50, nrow(metabolite_summary))]

cor_subset <- cor_matrix[top30_proteins, top50_metabolites]
fdr_subset <- fdr_matrix[top30_proteins, top50_metabolites]

pdf(file.path(OUT_DIR, "corrplot_top30x50.pdf"), width = 16, height = 10)
corrplot(cor_subset,
         method = "color",
         type = "full",
         tl.cex = 0.5,
         tl.col = "black",
         cl.cex = 0.7,
         col = colorRampPalette(c("#2166AC", "white", "#B2182B"))(200),
         is.corr = TRUE,
         p.mat = fdr_subset,
         sig.level = 0.05,
         insig = "blank",
         title = "Top 30 Proteins × Top 50 Metabolites",
         mar = c(0, 0, 2, 0))
dev.off()
cat("  Corrplot saved.\n")

# ==============================================================================
# PIPELINE COMPLETE
# ==============================================================================

cat("\n")
cat("================================================================\n")
cat("  PIPELINE COMPLETE\n")
cat("================================================================\n\n")
cat("Output directory:", OUT_DIR, "\n\n")
cat("Files:\n")
cat("  1. protein_metabolite_cor_matrix.rds\n")
cat("  2. protein_metabolite_p_matrix.rds\n")
cat("  3. protein_metabolite_fdr_matrix.rds\n")
cat("  4. protein_metabolite_significant_pairs.csv\n")
cat("  5. protein_metabolite_heatmap.pdf\n")
cat("  6. protein_metabolite_heatmap_biclustered.pdf\n")
cat("  7. hub_protein_metabolite_heatmap.pdf\n")
cat("  8. protein_metabolite_network_edges.csv\n")
cat("  9. hub_proteins_by_degree.csv\n")
cat("  10. protein_correlation_summary.csv\n")
cat("  11. metabolite_correlation_summary.csv\n")
cat("  12. correlation_distribution.pdf\n")
cat("  13. corrplot_top30x50.pdf\n")
cat("\n")
cat(sprintf("  N participants: %d\n", n_samples))
cat(sprintf("  N proteins: %d\n", nrow(cor_matrix)))
cat(sprintf("  N metabolites: %d\n", ncol(cor_matrix)))
cat(sprintf("  Significant pairs (FDR<0.05): %d\n", n_fdr))
cat("================================================================\n")
