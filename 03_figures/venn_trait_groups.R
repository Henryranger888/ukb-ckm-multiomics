# Venn Diagram for 4 Combined Trait Groups – Proteomics Only
# Uses FDR < 0.05 from association study results (same as upset_plots.py)
# Groups:
#   Cross-sectional Kidney = baseline eGFR ∪ UACR
#   Longitudinal Kidney    = kidney event ∪ eGFR slope
#   Lipid                  = LDL ∪ HDL ∪ TG
#   Blood Pressure         = SBP ∪ DBP

library(VennDiagram)
library(grid)

setwd("/path/to/data/ukb_analysis")
dir.create("upset_plots", showWarnings = FALSE)

FDR_THRESHOLD <- 0.05

# ── Helper: read and extract significant features ──
get_sig_features <- function(filepath) {
  df <- read.csv(filepath)
  tolower(trimws(df$feature[df$fdr_q < FDR_THRESHOLD]))
}

# ── File paths (PROTEOMICS only) ──
V0129  <- "association_study_v0129"
KIDNEY <- "kidney_regression_results"

# Build the 4 grouped sets (union of individual traits)
cat("Loading significant proteins (FDR < 0.05)...\n")
cat("A protein must be significant in ALL traits within a group.\n\n")

# 1. Cross-sectional Kidney = baseline eGFR ∩ UACR
egfr_base <- get_sig_features(file.path(KIDNEY, "egfr_proteomics_results.csv"))
uacr      <- get_sig_features(file.path(KIDNEY, "uacr_proteomics_results.csv"))
cat(sprintf("  Baseline eGFR : %d proteins\n", length(egfr_base)))
cat(sprintf("  UACR          : %d proteins\n", length(uacr)))
cs_kidney <- intersect(egfr_base, uacr)
cat(sprintf("  → Cross-sectional Kidney (intersect): %d proteins\n\n", length(cs_kidney)))

# 2. Longitudinal Kidney = kidney event ∩ eGFR slope
kidney_ev  <- get_sig_features(file.path(V0129, "kidney_cox_proteomics_results.csv"))
egfr_slope <- get_sig_features(file.path(V0129, "egfr_slope_lm_proteomics_results.csv"))
cat(sprintf("  Kidney Event : %d proteins\n", length(kidney_ev)))
cat(sprintf("  eGFR Slope   : %d proteins\n", length(egfr_slope)))
long_kidney <- intersect(kidney_ev, egfr_slope)
cat(sprintf("  → Longitudinal Kidney (intersect): %d proteins\n\n", length(long_kidney)))

# 3. Lipid = LDL ∩ HDL ∩ TG
ldl <- get_sig_features(file.path(V0129, "ldl_adjusted_lm_proteomics_results.csv"))
hdl <- get_sig_features(file.path(V0129, "hdl_lm_proteomics_results.csv"))
tg  <- get_sig_features(file.path(V0129, "tg_lm_proteomics_results.csv"))
cat(sprintf("  LDL : %d proteins\n", length(ldl)))
cat(sprintf("  HDL : %d proteins\n", length(hdl)))
cat(sprintf("  TG  : %d proteins\n", length(tg)))
lipid <- Reduce(intersect, list(ldl, hdl, tg))
cat(sprintf("  → Lipid (intersect): %d proteins\n\n", length(lipid)))

# 4. Blood Pressure = SBP ∩ DBP
sbp <- get_sig_features(file.path(V0129, "sbp_adjusted_lm_proteomics_results.csv"))
dbp <- get_sig_features(file.path(V0129, "dbp_adjusted_lm_proteomics_results.csv"))
cat(sprintf("  SBP : %d proteins\n", length(sbp)))
cat(sprintf("  DBP : %d proteins\n", length(dbp)))
bp <- intersect(sbp, dbp)
cat(sprintf("  → Blood Pressure (intersect): %d proteins\n\n", length(bp)))

# ── Assemble sets ──
sets <- list(
  "Cross-sectional\nKidney" = cs_kidney,
  "Longitudinal\nKidney"    = long_kidney,
  "Lipid"                   = lipid,
  "Blood\nPressure"         = bp
)

group_colors <- c("#27AE60", "#2980B9", "#E67E22", "#E74C3C")

# ── Generate Venn diagram ──
cat("Generating Venn diagram...\n")

venn.plot <- venn.diagram(
  x = sets,
  filename = NULL,
  
  # Title
  main = "Overlap of Significant Proteins Across Trait Groups",
  main.cex = 1.8,
  main.fontfamily = "sans",
  main.fontface = "bold",
  
  # Category labels
  category.names = names(sets),
  cat.cex = 1.3,
  cat.fontfamily = "sans",
  cat.fontface = "bold",
  cat.col = group_colors,
  
  # Circle appearance
  fill = group_colors,
  alpha = 0.35,
  col = group_colors,
  lwd = 2.5,
  
  # Number labels
  cex = 1.4,
  fontfamily = "sans",
  fontface = "bold",
  
  # Formatting
  margin = 0.12,
  scaled = FALSE,
  euler.d = FALSE
)

outfile <- "upset_plots/venn_proteomics_4groups.png"
png(outfile, width = 10, height = 10, units = "in", res = 300)
grid.newpage()
grid.draw(venn.plot)
dev.off()
cat(sprintf("✅ Saved: %s\n", outfile))

# ── Summary ──
cat("\n── Summary ──\n")
for (nm in names(sets)) {
  cat(sprintf("  %-25s : %d proteins\n", gsub("\n", " ", nm), length(sets[[nm]])))
}
common <- Reduce(intersect, sets)
cat(sprintf("\n  ALL FOUR GROUPS          : %d proteins\n", length(common)))

cat("\nDone!\n")
