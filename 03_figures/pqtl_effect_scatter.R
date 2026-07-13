# Effect Size Scatter Plot: INHBC pQTL vs Trait GWAS
# X-axis: Genetic effect on INHBC protein
# Y-axis: Effect on trait (LDL, eGFR)
# SNPs colored by LD with lead variant

library(data.table)
library(ggplot2)
library(cowplot)

# Set working directory
setwd("/path/to/data/Trait_GWAS")

# ============================================
# 1. Load INHBC cis-pQTL data
# ============================================
message("Loading INHBC pQTL data...")
inhbc <- fread("gunzip -c INHBC_cis_trunk.txt.gz")
setnames(inhbc, c("CHROM", "POS19", "ID", "rsid", "ALLELE0", "ALLELE1", "A1FREQ", 
                  "INFO", "N", "TEST", "BETA", "SE", "CHISQ", "LOG10P"))

# Identify lead SNP (most significant)
inhbc_lead <- inhbc[which.max(LOG10P)]
lead_pos <- inhbc_lead$POS19
lead_rsid <- inhbc_lead$rsid
message(paste("INHBC lead SNP:", lead_rsid, "at chr", inhbc_lead$CHROM, ":", lead_pos))
message(paste("Lead SNP effect:", round(inhbc_lead$BETA, 4), "SE:", round(inhbc_lead$SE, 4)))

# Create unique SNP ID for matching
inhbc[, snp_id := paste(CHROM, POS19, sep = ":")]

# ============================================
# 2. Load eGFR GWAS data (for chr12 region)
# ============================================
message("Loading eGFR GWAS data...")
# eGFR file is large, so we'll filter for chr12 region only using fread
egfr <- fread("eGFR_GWAS.txt")

# Check column names
message("eGFR columns: ", paste(colnames(egfr), collapse = ", "))

# Filter for chr12 (INHBC region)
egfr_chr12 <- egfr[CHR == 12]
message(paste("eGFR chr12 SNPs:", nrow(egfr_chr12)))

# Create unique SNP ID for matching
egfr_chr12[, snp_id := paste(CHR, POS, sep = ":")]

# ============================================
# 3. Load LDL GWAS data (for chr12 region)
# ============================================
message("Loading LDL GWAS data...")
# LDL file is very large, extract chr12 first
ldl_cmd <- "gunzip -c 'LDL_INV_EUR_HRC_1KGP3_others_ALL.meta.singlevar.results.gz' | awk -F'\\t' 'NR==1 || $2==12'"
ldl <- fread(cmd = ldl_cmd)

message("LDL columns: ", paste(colnames(ldl), collapse = ", "))
message(paste("LDL chr12 SNPs:", nrow(ldl)))

# Create unique SNP ID for matching
ldl[, snp_id := paste(CHROM, POS_b37, sep = ":")]

# ============================================
# 4. Merge datasets
# ============================================
message("Merging datasets...")

# Merge INHBC with eGFR
merged_egfr <- merge(inhbc, egfr_chr12, by = "snp_id", suffixes = c("_inhbc", "_egfr"))
message(paste("INHBC-eGFR merged SNPs:", nrow(merged_egfr)))

# Merge INHBC with LDL
merged_ldl <- merge(inhbc, ldl, by = "snp_id", suffixes = c("_inhbc", "_ldl"))
message(paste("INHBC-LDL merged SNPs:", nrow(merged_ldl)))

# ============================================
# 5. Allele harmonization
# ============================================
# For eGFR: Check if alleles match or need to be flipped
harmonize_alleles <- function(dt, a1_col1, a2_col1, a1_col2, a2_col2, beta_col, flip_suffix = "_harm") {
  dt <- copy(dt)
  
  # Exact match
  dt[, exact_match := (get(a1_col1) == get(a1_col2) & get(a2_col1) == get(a2_col2))]
  
  # Flipped match
  dt[, flip_match := (get(a1_col1) == get(a2_col2) & get(a2_col1) == get(a1_col2))]
  
  # Create harmonized beta
  dt[, (paste0(beta_col, flip_suffix)) := fifelse(exact_match, get(beta_col),
                                                   fifelse(flip_match, -get(beta_col), NA_real_))]
  
  # Keep only matched SNPs
  dt <- dt[exact_match == TRUE | flip_match == TRUE]
  
  return(dt)
}

# Check merged column names
message("Merged eGFR columns: ", paste(colnames(merged_egfr), collapse = ", "))
message("Merged LDL columns: ", paste(colnames(merged_ldl), collapse = ", "))

# The BETA column from INHBC pQTL is just "BETA" (no suffix needed since it's first in merge)
# The BETA column from eGFR is "BETA" but may have different behavior

# For eGFR, the BETA column from eGFR file is just "BETA" but INHBC BETA might be renamed
# Let's check and use correct column names
# After merge with suffixes, INHBC BETA -> BETA_inhbc, eGFR BETA stays as BETA

# Harmonize eGFR (ALLELE0/ALLELE1 vs REF/ALT)
# Need to find the actual eGFR beta column name after merge
egfr_beta_col <- grep("^BETA$|BETA_egfr", names(merged_egfr), value = TRUE)
egfr_beta_col <- egfr_beta_col[!grepl("inhbc", egfr_beta_col, ignore.case = TRUE)][1]
message("eGFR beta column: ", egfr_beta_col)

merged_egfr <- harmonize_alleles(merged_egfr, "ALLELE0", "ALLELE1", "REF", "ALT", egfr_beta_col, "_harm")
message(paste("After eGFR harmonization:", nrow(merged_egfr), "SNPs"))

# Harmonize LDL (ALLELE0/ALLELE1 vs REF/ALT)
merged_ldl <- harmonize_alleles(merged_ldl, "ALLELE0", "ALLELE1", "REF", "ALT", "EFFECT_SIZE", "_harm")
message(paste("After LDL harmonization:", nrow(merged_ldl), "SNPs"))

# Ensure numeric conversion
# Get the INHBC beta column name (should have suffix _inhbc if merge added suffix)
inhbc_beta_col_egfr <- grep("BETA.*inhbc|^BETA$", names(merged_egfr), value = TRUE)[1]
inhbc_beta_col_ldl <- grep("BETA.*inhbc|^BETA$", names(merged_ldl), value = TRUE)[1]
message("INHBC beta column in eGFR data: ", inhbc_beta_col_egfr)
message("INHBC beta column in LDL data: ", inhbc_beta_col_ldl)

# Get harmonized beta column names
harm_beta_egfr <- paste0(egfr_beta_col, "_harm")
harm_beta_ldl <- "EFFECT_SIZE_harm"

# Convert to numeric and create clean columns
merged_egfr[, beta_inhbc := as.numeric(get(inhbc_beta_col_egfr))]
merged_egfr[, beta_trait := as.numeric(get(harm_beta_egfr))]
merged_ldl[, beta_inhbc := as.numeric(get(inhbc_beta_col_ldl))]
merged_ldl[, beta_trait := as.numeric(get(harm_beta_ldl))]

# ============================================
# 6. Calculate LD using LocusZoom portaldev API
# Fetches real r² values from 1000 Genomes EUR population
# NO TOKEN REQUIRED
# ============================================

library(httr)
library(jsonlite)

# LocusZoom API settings
LD_API_BASE <- "https://portaldev.sph.umich.edu/api/v1/pair/LD/results/"
LD_REFERENCE <- 1  # 1000G EUR

# Get chromosome and position range from INHBC data
inhbc_chrom <- unique(inhbc$CHROM)[1]
inhbc_start <- min(inhbc$POS19)
inhbc_end <- max(inhbc$POS19)

# Format anchor variant for API: "chr:pos_ref/alt"
# We need to find the alleles for the lead SNP
lead_snp_data <- inhbc[rsid == lead_rsid]
if (nrow(lead_snp_data) > 0) {
  anchor_variant <- paste0(inhbc_chrom, ":", lead_pos, "_", 
                           lead_snp_data$ALLELE0[1], "/", lead_snp_data$ALLELE1[1])
} else {
  # Fallback format
  anchor_variant <- paste0(inhbc_chrom, ":", lead_pos, "_C/T")
}
message(paste("Anchor variant for LD query:", anchor_variant))

fetch_ld_from_locuszoom <- function(anchor_variant, chrom, start, end, chunk_size = 100000) {
  message(paste("Fetching LD data from LocusZoom API for", anchor_variant, "..."))
  message(paste("Region: chr", chrom, ":", format(start, big.mark=","), "-", format(end, big.mark=","), sep=""))
  
  all_ld <- data.table(position = integer(), r2 = numeric())
  current_start <- start
  
  while (current_start < end) {
    current_end <- min(current_start + chunk_size, end)
    
    # Build API query
    filter_str <- sprintf(
      "reference eq %d and chromosome2 eq '%d' and position2 ge %d and position2 le %d and variant1 eq '%s'",
      LD_REFERENCE, chrom, current_start, current_end, anchor_variant
    )
    
    tryCatch({
      response <- GET(
        LD_API_BASE,
        query = list(filter = filter_str, limit = 10000),
        timeout(120)
      )
      
      if (status_code(response) == 200) {
        data <- fromJSON(content(response, "text", encoding = "UTF-8"))
        
        if (!is.null(data$data) && !is.null(data$data$position2)) {
          positions <- data$data$position2
          rsquares <- data$data$rsquare
          
          chunk_ld <- data.table(position = positions, r2 = rsquares)
          all_ld <- rbind(all_ld, chunk_ld)
          
          message(paste("  Chunk", format(current_start, big.mark=","), "-", 
                       format(current_end, big.mark=","), ":", length(positions), "variants"))
        }
      } else {
        message(paste("  API error for chunk:", status_code(response)))
      }
    }, error = function(e) {
      message(paste("  Exception for chunk:", e$message))
    })
    
    current_start <- current_end + 1
    Sys.sleep(0.2)  # Rate limiting
  }
  
  message(paste("Total LD values retrieved:", nrow(all_ld)))
  return(all_ld)
}

# Fetch LD data
ld_by_pos <- fetch_ld_from_locuszoom(anchor_variant, inhbc_chrom, inhbc_start, inhbc_end)

# Add anchor position with r2 = 1
ld_by_pos <- rbind(ld_by_pos, data.table(position = lead_pos, r2 = 1.0))

# Check how many positions got LD values
message(paste("SNPs with LD data:", nrow(ld_by_pos)))

# Merge LD data with datasets by position
merged_egfr <- merge(merged_egfr, ld_by_pos, by.x = "POS19", by.y = "position", all.x = TRUE)
setnames(merged_egfr, "r2", "ld_r2", skip_absent = TRUE)

merged_ldl <- merge(merged_ldl, ld_by_pos, by.x = "POS19", by.y = "position", all.x = TRUE)
setnames(merged_ldl, "r2", "ld_r2", skip_absent = TRUE)

# Keep NA for missing LD (will be shown as gray)
# Only set lead SNP to r2 = 1
merged_egfr[POS19 == lead_pos, ld_r2 := 1.0]
merged_ldl[POS19 == lead_pos, ld_r2 := 1.0]

# Categorize LD for coloring - include NA as separate category
ld_breaks <- c(0, 0.2, 0.4, 0.6, 0.8, 1.0)
ld_labels <- c("0.0-0.2", "0.2-0.4", "0.4-0.6", "0.6-0.8", "0.8-1.0")

# Cut with NA preserved (don't fill NA with 0)
merged_egfr[, ld_cat := cut(ld_r2, breaks = ld_breaks, labels = ld_labels, include.lowest = TRUE)]
merged_ldl[, ld_cat := cut(ld_r2, breaks = ld_breaks, labels = ld_labels, include.lowest = TRUE)]

# ============================================
# 7. Create scatter plots
# ============================================
# LocusZoom-style colors for LD (improved 0.2-0.4 color)
ld_colors <- c("0.0-0.2" = "#4575B4",    # Dark Blue
               "0.2-0.4" = "#74ADD1",    # Steel Blue (better than light blue)
               "0.4-0.6" = "#FDAE61",    # Orange-Yellow
               "0.6-0.8" = "#F46D43",    # Orange
               "0.8-1.0" = "#D73027")    # Red

# Helper function to format p-value nicely
format_pvalue <- function(p) {
  if (p < 1e-300) {
    return(expression(italic(P) < 10^-300))
  }
  exponent <- floor(log10(p))
  mantissa <- p / 10^exponent
  # Return formatted string
  sprintf("italic(P) == %.1f %%*%% 10^%d", mantissa, exponent)
}

# Get lead SNP data for annotation
lead_egfr <- merged_egfr[POS19 == lead_pos]
lead_ldl <- merged_ldl[POS19 == lead_pos]

# Calculate correlations first
cor_egfr <- cor.test(merged_egfr$beta_inhbc, merged_egfr$beta_trait)
cor_ldl <- cor.test(merged_ldl$beta_inhbc, merged_ldl$beta_trait)

# Get axis limits for annotation positioning
egfr_xlim <- range(merged_egfr$beta_inhbc, na.rm = TRUE)
egfr_ylim <- range(merged_egfr$beta_trait, na.rm = TRUE)
ldl_xlim <- range(merged_ldl$beta_inhbc, na.rm = TRUE)
ldl_ylim <- range(merged_ldl$beta_trait, na.rm = TRUE)

# ============================================
# Plot for eGFR
# ============================================
# Order data so high r² SNPs are plotted last (on top)
merged_egfr_ordered <- merged_egfr[order(ld_r2, na.last = FALSE)]
p_egfr <- ggplot(merged_egfr_ordered, aes(x = beta_inhbc, y = beta_trait, color = ld_cat)) +
  geom_point(alpha = 0.7, size = 2) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray40") +
  geom_smooth(method = "lm", se = FALSE, color = "black", linetype = "solid", linewidth = 0.8) +
  scale_color_manual(values = ld_colors, name = expression(r^2)) +
  labs(
    x = "INHBC cis-pQTL",
    y = "eGFR GWAS"
  ) +
  theme_bw() +
  theme(
    plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
    axis.title = element_text(face = "bold", size = 11),
    legend.position = "right",
    panel.grid.minor = element_blank(),
    plot.margin = margin(t = 25, r = 10, b = 10, l = 10)
  ) +
  coord_cartesian(clip = "off")

# Add lead SNP diamond marker (smaller) and arrow annotation for eGFR
if (nrow(lead_egfr) > 0) {
  # Position for label (upper left corner)
  label_x <- egfr_xlim[1] + 0.1 * diff(egfr_xlim)
  label_y <- egfr_ylim[2] + 0.15 * diff(egfr_ylim)
  
  p_egfr <- p_egfr +
    geom_point(data = lead_egfr, aes(x = beta_inhbc, y = beta_trait),
               shape = 18, size = 4, color = "purple", show.legend = FALSE) +
    annotate("segment", 
             x = label_x + 0.02, y = label_y - 0.02,
             xend = lead_egfr$beta_inhbc[1], yend = lead_egfr$beta_trait[1],
             arrow = arrow(length = unit(0.15, "cm"), type = "closed"),
             color = "gray30", linewidth = 0.4) +
    annotate("label", x = label_x, y = label_y, label = lead_rsid,
             fontface = "bold", size = 3.5, fill = "white", 
             label.padding = unit(0.2, "lines"))
}

# Add r and p above plot with proper formatting
# Format p-value for title
egfr_exp <- floor(log10(cor_egfr$p.value))
egfr_mant <- round(cor_egfr$p.value / 10^egfr_exp, 1)
egfr_title <- bquote(italic(r) ~ "=" ~ .(sprintf("%.3f", cor_egfr$estimate)) * "," ~
                     italic(P) ~ "=" ~ .(egfr_mant) ~ "\u00D7" ~ 10^.(egfr_exp))
p_egfr <- p_egfr + ggtitle(egfr_title)

# ============================================
# Plot for LDL
# ============================================
# Order data so high r² SNPs are plotted last (on top)
merged_ldl_ordered <- merged_ldl[order(ld_r2, na.last = FALSE)]
p_ldl <- ggplot(merged_ldl_ordered, aes(x = beta_inhbc, y = beta_trait, color = ld_cat)) +
  geom_point(alpha = 0.7, size = 2) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray40") +
  geom_smooth(method = "lm", se = FALSE, color = "black", linetype = "solid", linewidth = 0.8) +
  scale_color_manual(values = ld_colors, name = expression(r^2)) +
  labs(
    x = "INHBC cis-pQTL",
    y = "LDL GWAS"
  ) +
  theme_bw() +
  theme(
    plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
    axis.title = element_text(face = "bold", size = 11),
    legend.position = "right",
    panel.grid.minor = element_blank(),
    plot.margin = margin(t = 25, r = 10, b = 10, l = 10)
  ) +
  coord_cartesian(clip = "off")

# Add lead SNP diamond marker (smaller) and arrow annotation for LDL
if (nrow(lead_ldl) > 0) {
  # Position for label (upper left corner)
  label_x <- ldl_xlim[1] + 0.1 * diff(ldl_xlim)
  label_y <- ldl_ylim[2] + 0.15 * diff(ldl_ylim)
  
  p_ldl <- p_ldl +
    geom_point(data = lead_ldl, aes(x = beta_inhbc, y = beta_trait),
               shape = 18, size = 4, color = "purple", show.legend = FALSE) +
    annotate("segment", 
             x = label_x + 0.02, y = label_y - 0.005,
             xend = lead_ldl$beta_inhbc[1], yend = lead_ldl$beta_trait[1],
             arrow = arrow(length = unit(0.15, "cm"), type = "closed"),
             color = "gray30", linewidth = 0.4) +
    annotate("label", x = label_x, y = label_y, label = lead_rsid,
             fontface = "bold", size = 3.5, fill = "white", 
             label.padding = unit(0.2, "lines"))
}

# Add r and p above plot with proper formatting
# Format p-value for title
ldl_exp <- floor(log10(cor_ldl$p.value))
ldl_mant <- round(cor_ldl$p.value / 10^ldl_exp, 1)
ldl_title <- bquote(italic(r) ~ "=" ~ .(sprintf("%.3f", cor_ldl$estimate)) * "," ~
                    italic(P) ~ "=" ~ .(ldl_mant) ~ "\u00D7" ~ 10^.(ldl_exp))
p_ldl <- p_ldl + ggtitle(ldl_title)

# ============================================
# 8. Save as SEPARATE plots
# ============================================

# Save eGFR plot separately
ggsave("INHBC_effect_scatter_eGFR.png", p_egfr, width = 7, height = 6, dpi = 300)
ggsave("INHBC_effect_scatter_eGFR.pdf", p_egfr, width = 7, height = 6)

# Save LDL plot separately
ggsave("INHBC_effect_scatter_LDL.png", p_ldl, width = 7, height = 6, dpi = 300)
ggsave("INHBC_effect_scatter_LDL.pdf", p_ldl, width = 7, height = 6)

# Also save combined for reference
combined_plot <- plot_grid(p_egfr, p_ldl, ncol = 2, align = "h", labels = c("A", "B"))
ggsave("INHBC_effect_scatter_eGFR_LDL.png", combined_plot, width = 14, height = 6, dpi = 300)
ggsave("INHBC_effect_scatter_eGFR_LDL.pdf", combined_plot, width = 14, height = 6)

message("Plots saved!")
message("\nSummary:")
message(paste("  eGFR correlation: r =", round(cor_egfr$estimate, 3), 
              ", p =", format(cor_egfr$p.value, scientific = TRUE, digits = 2)))
message(paste("  LDL correlation: r =", round(cor_ldl$estimate, 3), 
              ", p =", format(cor_ldl$p.value, scientific = TRUE, digits = 2)))

# Save correlation stats
stats_df <- data.frame(
  Trait = c("eGFR", "LDL"),
  n_SNPs = c(nrow(merged_egfr), nrow(merged_ldl)),
  correlation_r = c(cor_egfr$estimate, cor_ldl$estimate),
  p_value = c(cor_egfr$p.value, cor_ldl$p.value)
)
fwrite(stats_df, "INHBC_effect_scatter_stats.csv")
message("Statistics saved to INHBC_effect_scatter_stats.csv")
message("\nSeparate plots saved:")
message("  - INHBC_effect_scatter_eGFR.png/pdf")
message("  - INHBC_effect_scatter_LDL.png/pdf")
