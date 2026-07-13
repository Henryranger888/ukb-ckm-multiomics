#!/usr/bin/env Rscript
#
# COLOC Analysis - pQTL vs Trait GWAS (Endothelin Pathway)
# 
# Matches SNPs by chr:pos, then harmonizes alleles:
# - Exact match: EA:OA identical -> use original beta/EAF
# - Flipped match: EA:OA swapped -> flip beta (x -1) and EAF (1 - EAF)
# - Mismatch: different alleles -> exclude
#
# Filter: Only require trait GW-significant (P < 5e-8), no pQTL filter

suppressPackageStartupMessages({
    library(coloc)
    library(data.table)
})

# Significance threshold for trait (only filter trait, not pQTL)
TRAIT_SIG_THRESHOLD <- 5e-8
MIN_OVERLAP <- 50

# Define loci to analyze
loci <- list(
  list(protein="EDN1", pqtl_file="EDN1_cis_trunk.txt.gz", trait="BMI", rsid="rs2228213", chr=6, pos=12124855),
  list(protein="EDN1", pqtl_file="EDN1_cis_trunk.txt.gz", trait="BMI", rsid="rs9367368", chr=6, pos=13189275),
  list(protein="EDN1", pqtl_file="EDN1_cis_trunk.txt.gz", trait="CAD", rsid="rs9349379", chr=6, pos=12903957),
  list(protein="EDN1", pqtl_file="EDN1_cis_trunk.txt.gz", trait="LDL", rsid="rs59408219", chr=6, pos=11850754),
  list(protein="EDNRB", pqtl_file="EDNRB_cis_trunk.txt.gz", trait="BMI", rsid="rs1668633", chr=13, pos=78371890),
  list(protein="ECE1", pqtl_file="ECE1_cis_trunk.txt.gz", trait="eGFR", rsid="rs12132412", chr=1, pos=21820042)
)

window <- 100000  # ±100kb

# Trait GWAS file mappings
trait_configs <- list(
  BMI = list(
    file = "BMI_GWAS.txt",
    chr_col = "CHR", pos_col = "POS",
    ea_col = "Tested_Allele", oa_col = "Other_Allele",
    beta_col = "BETA", se_col = "SE", p_col = "P",
    eaf_col = "Freq_Tested_Allele_in_HRS", n_col = "N",
    type = "quant"
  ),
  CAD = list(
    file = "cad_gwas.txt",
    chr_col = "chr", pos_col = "bp",
    ea_col = "a1", oa_col = "a2",
    beta_col = "beta", se_col = "se", p_col = "pval",
    eaf_col = "af", n_col = "N",
    type = "cc"
  ),
  eGFR = list(
    file = "eGFR_GWAS.txt",
    chr_col = "CHR", pos_col = "POS",
    ea_col = "ALT", oa_col = "REF",
    beta_col = "BETA", se_col = "SE", p_col = "P.value",
    eaf_col = "Freq_ALT", n_col = "N",
    type = "quant"
  ),
  LDL = list(
    file = "LDL_INV_EUR_HRC_1KGP3_others_ALL.meta.singlevar.results.gz",
    chr_col = "CHROM", pos_col = "POS_b37",
    ea_col = "ALT", oa_col = "REF",
    beta_col = "EFFECT_SIZE", se_col = "SE", p_col = "pvalue",
    eaf_col = "POOLED_ALT_AF", n_col = "N",
    type = "quant"
  )
)

cat("===========================================\n")
cat("COLOC Analysis - pQTL vs Trait GWAS\n")
cat("Endothelin Pathway: EDN1, EDNRB, ECE1\n")
cat("===========================================\n")
cat("Trait significance threshold:", TRAIT_SIG_THRESHOLD, "\n")
cat("pQTL filter: NONE (run all loci)\n")
cat("Min overlap:", MIN_OVERLAP, "\n")
cat("Window: ±", window/1000, "kb\n\n")

all_results <- list()

for (i in seq_along(loci)) {
  locus <- loci[[i]]
  
  cat("\n========================================\n")
  cat(sprintf("Locus %d/%d: %s x %s (%s)\n", i, length(loci), locus$protein, locus$trait, locus$rsid))
  cat(sprintf("Region: chr%d:%d-%d\n", locus$chr, locus$pos - window, locus$pos + window))
  cat("========================================\n")
  
  start <- locus$pos - window
  end <- locus$pos + window
  
  # Load pQTL data
  cat("Loading pQTL:", locus$pqtl_file, "\n")
  pqtl <- fread(cmd = sprintf("gzcat '%s'", locus$pqtl_file))
  pqtl_region <- pqtl[CHROM == locus$chr & POS19 >= start & POS19 <= end]
  
  # Standardize pQTL columns
  pqtl_region[, chrpos := paste(CHROM, POS19, sep = ":")]
  pqtl_region[, EA_upper := toupper(ALLELE1)]  # ALLELE1 is effect allele
  pqtl_region[, OA_upper := toupper(ALLELE0)]
  pqtl_region[, pval := 10^(-LOG10P)]
  
  cat("pQTL SNPs in region:", nrow(pqtl_region), "\n")
  
  # Load trait GWAS data
  trait_cfg <- trait_configs[[locus$trait]]
  cat("Loading trait GWAS:", trait_cfg$file, "\n")
  
  if (grepl("\\.gz$", trait_cfg$file)) {
    trait <- fread(cmd = sprintf("gzcat '%s'", trait_cfg$file))
  } else {
    trait <- fread(trait_cfg$file)
  }
  
  # Filter to region
  trait_region <- trait[get(trait_cfg$chr_col) == locus$chr & 
                        get(trait_cfg$pos_col) >= start & 
                        get(trait_cfg$pos_col) <= end]
  
  # Standardize trait columns
  trait_region[, chrpos := paste(get(trait_cfg$chr_col), get(trait_cfg$pos_col), sep = ":")]
  trait_region[, EA_upper := toupper(get(trait_cfg$ea_col))]
  trait_region[, OA_upper := toupper(get(trait_cfg$oa_col))]
  
  cat("Trait SNPs in region:", nrow(trait_region), "\n")
  
  # Find overlapping positions
  common_pos <- intersect(pqtl_region$chrpos, trait_region$chrpos)
  
  if (length(common_pos) < MIN_OVERLAP) {
    cat("FAILED: Low overlap (", length(common_pos), ")\n")
    all_results[[i]] <- data.frame(
      protein = locus$protein, trait = locus$trait, rsid = locus$rsid,
      chr = locus$chr, pos = locus$pos,
      n_overlap = length(common_pos), n_exact = NA, n_flipped = NA,
      n_sig_trait = NA, status = "FAILED_LOW_OVERLAP",
      PP.H0 = NA, PP.H1 = NA, PP.H2 = NA, PP.H3 = NA, PP.H4 = NA
    )
    next
  }
  
  # Subset to common positions and remove duplicates
  pqtl_sub <- pqtl_region[chrpos %in% common_pos][!duplicated(chrpos)]
  trait_sub <- trait_region[chrpos %in% common_pos][!duplicated(chrpos)]
  
  # Merge on chrpos
  setkey(pqtl_sub, chrpos)
  setkey(trait_sub, chrpos)
  merged <- merge(pqtl_sub, trait_sub, by = "chrpos", suffixes = c("_p", "_t"))
  
  # Determine allele alignment
  merged[, allele_match := "mismatch"]
  merged[EA_upper_p == EA_upper_t & OA_upper_p == OA_upper_t, allele_match := "exact"]
  merged[EA_upper_p == OA_upper_t & OA_upper_p == EA_upper_t, allele_match := "flipped"]
  
  n_exact <- sum(merged$allele_match == "exact")
  n_flipped <- sum(merged$allele_match == "flipped")
  n_mismatch <- sum(merged$allele_match == "mismatch")
  
  cat("Allele matching - Exact:", n_exact, "Flipped:", n_flipped, "Mismatch:", n_mismatch, "\n")
  
  # Keep only exact and flipped matches
  merged <- merged[allele_match %in% c("exact", "flipped")]
  
  if (nrow(merged) < MIN_OVERLAP) {
    cat("FAILED: Low overlap after allele matching (", nrow(merged), ")\n")
    all_results[[i]] <- data.frame(
      protein = locus$protein, trait = locus$trait, rsid = locus$rsid,
      chr = locus$chr, pos = locus$pos,
      n_overlap = nrow(merged), n_exact = n_exact, n_flipped = n_flipped,
      n_sig_trait = NA, status = "FAILED_LOW_OVERLAP_AFTER_ALLELE",
      PP.H0 = NA, PP.H1 = NA, PP.H2 = NA, PP.H3 = NA, PP.H4 = NA
    )
    next
  }
  
  # Harmonize trait beta and EAF for flipped alleles
  # After merge, trait columns may have _t suffix
  trait_beta_col <- trait_cfg$beta_col
  trait_eaf_col <- trait_cfg$eaf_col
  
  # Check if column has suffix
  if (paste0(trait_beta_col, "_t") %in% names(merged)) {
    trait_beta_col <- paste0(trait_beta_col, "_t")
  }
  if (paste0(trait_eaf_col, "_t") %in% names(merged)) {
    trait_eaf_col <- paste0(trait_eaf_col, "_t")
  }
  
  merged[, beta_trait_harm := as.numeric(get(trait_beta_col))]
  merged[, eaf_trait_harm := as.numeric(get(trait_eaf_col))]
  merged[allele_match == "flipped", beta_trait_harm := -beta_trait_harm]
  merged[allele_match == "flipped", eaf_trait_harm := 1 - eaf_trait_harm]
  
  # Check significant SNPs in trait ONLY
  trait_p_col <- trait_cfg$p_col
  if (paste0(trait_p_col, "_t") %in% names(merged)) {
    trait_p_col <- paste0(trait_p_col, "_t")
  }
  n_sig_trait <- sum(as.numeric(merged[[trait_p_col]]) < TRAIT_SIG_THRESHOLD, na.rm = TRUE)
  
  cat("Trait significant SNPs (P <", TRAIT_SIG_THRESHOLD, "):", n_sig_trait, "\n")
  
  if (n_sig_trait < 1) {
    cat("FAILED: No significant trait SNPs\n")
    all_results[[i]] <- data.frame(
      protein = locus$protein, trait = locus$trait, rsid = locus$rsid,
      chr = locus$chr, pos = locus$pos,
      n_overlap = nrow(merged), n_exact = n_exact, n_flipped = n_flipped,
      n_sig_trait = n_sig_trait, status = "FAILED_NO_SIG_TRAIT",
      PP.H0 = NA, PP.H1 = NA, PP.H2 = NA, PP.H3 = NA, PP.H4 = NA
    )
    next
  }
  
  # Prepare pQTL dataset
  # pQTL columns might have _p suffix if trait has same column names
  pqtl_beta_col <- if ("BETA_p" %in% names(merged)) "BETA_p" else "BETA"
  pqtl_se_col <- if ("SE_p" %in% names(merged)) "SE_p" else "SE"
  pqtl_eaf_col <- if ("A1FREQ_p" %in% names(merged)) "A1FREQ_p" else "A1FREQ"
  
  pqtl_eaf <- merged[[pqtl_eaf_col]]
  pqtl_eaf[is.na(pqtl_eaf) | pqtl_eaf <= 0 | pqtl_eaf >= 1] <- 0.5
  pqtl_se <- merged[[pqtl_se_col]]
  pqtl_varbeta <- pqtl_se^2
  pqtl_beta <- merged[[pqtl_beta_col]]
  
  # N column might have _p suffix after merge
  pqtl_n_col <- if ("N_p" %in% names(merged)) "N_p" else "N"
  pqtl_N <- median(merged[[pqtl_n_col]], na.rm = TRUE)
  
  dataset1 <- list(
    beta = pqtl_beta,
    varbeta = pqtl_varbeta,
    snp = merged$chrpos,
    position = merged$POS19,
    type = "quant",
    N = pqtl_N,
    MAF = pmin(pqtl_eaf, 1 - pqtl_eaf)
  )
  
  # Prepare trait dataset (using harmonized values)
  trait_eaf <- merged$eaf_trait_harm
  trait_eaf[is.na(trait_eaf) | trait_eaf <= 0 | trait_eaf >= 1] <- 0.5
  trait_se_col <- trait_cfg$se_col
  if (paste0(trait_se_col, "_t") %in% names(merged)) {
    trait_se_col <- paste0(trait_se_col, "_t")
  }
  trait_varbeta <- as.numeric(merged[[trait_se_col]])^2
  
  trait_n_col <- trait_cfg$n_col
  if (paste0(trait_n_col, "_t") %in% names(merged)) {
    trait_n_col <- paste0(trait_n_col, "_t")
  }
  trait_N <- median(as.numeric(merged[[trait_n_col]]), na.rm = TRUE)
  
  dataset2 <- list(
    beta = merged$beta_trait_harm,
    varbeta = trait_varbeta,
    snp = merged$chrpos,
    position = merged$POS19,
    type = trait_cfg$type,
    N = trait_N,
    MAF = pmin(trait_eaf, 1 - trait_eaf)
  )
  if (trait_cfg$type == "cc") dataset2$s <- 0.1
  
  # Filter valid SNPs
  valid_idx <- !is.na(dataset1$beta) & !is.na(dataset1$varbeta) &
               !is.na(dataset2$beta) & !is.na(dataset2$varbeta) &
               dataset1$varbeta > 0 & dataset2$varbeta > 0 &
               !is.na(dataset1$MAF) & !is.na(dataset2$MAF) &
               dataset1$MAF > 0 & dataset2$MAF > 0
  
  cat("Valid SNPs for coloc:", sum(valid_idx), "\n")
  
  if (sum(valid_idx) < MIN_OVERLAP) {
    cat("FAILED: Insufficient valid data\n")
    all_results[[i]] <- data.frame(
      protein = locus$protein, trait = locus$trait, rsid = locus$rsid,
      chr = locus$chr, pos = locus$pos,
      n_overlap = sum(valid_idx), n_exact = n_exact, n_flipped = n_flipped,
      n_sig_trait = n_sig_trait, status = "FAILED_INVALID_DATA",
      PP.H0 = NA, PP.H1 = NA, PP.H2 = NA, PP.H3 = NA, PP.H4 = NA
    )
    next
  }
  
  # Subset to valid
  for (field in c("beta", "varbeta", "snp", "position", "MAF")) {
    dataset1[[field]] <- dataset1[[field]][valid_idx]
    dataset2[[field]] <- dataset2[[field]][valid_idx]
  }
  
  # Run coloc
  cat("Running coloc.abf...\n")
  result <- tryCatch({
    coloc.abf(dataset1, dataset2)
  }, error = function(e) {
    cat("ERROR:", e$message, "\n")
    NULL
  })
  
  if (is.null(result)) {
    all_results[[i]] <- data.frame(
      protein = locus$protein, trait = locus$trait, rsid = locus$rsid,
      chr = locus$chr, pos = locus$pos,
      n_overlap = sum(valid_idx), n_exact = n_exact, n_flipped = n_flipped,
      n_sig_trait = n_sig_trait, status = "FAILED_COLOC_ERROR",
      PP.H0 = NA, PP.H1 = NA, PP.H2 = NA, PP.H3 = NA, PP.H4 = NA
    )
    next
  }
  
  cat("\n*** COLOC RESULTS ***\n")
  cat("PP.H0 (neither):", sprintf("%.4f", result$summary["PP.H0.abf"]), "\n")
  cat("PP.H1 (pQTL only):", sprintf("%.4f", result$summary["PP.H1.abf"]), "\n")
  cat("PP.H2 (trait only):", sprintf("%.4f", result$summary["PP.H2.abf"]), "\n")
  cat("PP.H3 (both, different):", sprintf("%.4f", result$summary["PP.H3.abf"]), "\n")
  cat("PP.H4 (colocalized):", sprintf("%.4f", result$summary["PP.H4.abf"]), "\n")
  
  all_results[[i]] <- data.frame(
    protein = locus$protein, trait = locus$trait, rsid = locus$rsid,
    chr = locus$chr, pos = locus$pos,
    n_overlap = sum(valid_idx), n_exact = n_exact, n_flipped = n_flipped,
    n_sig_trait = n_sig_trait, status = "SUCCESS",
    PP.H0 = result$summary["PP.H0.abf"],
    PP.H1 = result$summary["PP.H1.abf"],
    PP.H2 = result$summary["PP.H2.abf"],
    PP.H3 = result$summary["PP.H3.abf"],
    PP.H4 = result$summary["PP.H4.abf"]
  )
}

# Combine results
final_results <- do.call(rbind, all_results)

# Print final summary
cat("\n\n===========================================\n")
cat("FINAL COLOC RESULTS SUMMARY\n")
cat("===========================================\n")
print(final_results[, c("protein", "trait", "rsid", "n_overlap", "status", "PP.H4")])

# Interpretation
cat("\n--- INTERPRETATION ---\n")
for (j in 1:nrow(final_results)) {
  r <- final_results[j,]
  if (r$status == "SUCCESS") {
    pp4 <- r$PP.H4
    interp <- if (pp4 > 0.8) "STRONG colocalization" 
              else if (pp4 > 0.5) "Moderate colocalization"
              else if (pp4 > 0.2) "Weak evidence"
              else "No colocalization"
    cat(sprintf("%s x %s: PP.H4=%.3f -> %s\n", r$protein, r$trait, pp4, interp))
  } else {
    cat(sprintf("%s x %s: %s\n", r$protein, r$trait, r$status))
  }
}

# Save results
output_file <- "endothelin_coloc_results.csv"
write.csv(final_results, output_file, row.names = FALSE)
cat("\nResults saved to:", output_file, "\n")
