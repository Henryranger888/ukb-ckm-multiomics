#!/usr/bin/env Rscript
###############################################################################
# Colocalization (coloc.abf) with allele harmonization
#
# Tests colocalization between ONE exposure (e.g. a metabolite mGWAS) and every
# locus-level "trunk" file of an outcome trait. Alleles are matched exactly or
# flipped (with beta / EAF correction); loci without enough overlap or without
# a genome-wide-significant SNP in BOTH datasets are skipped and logged.
#
# Usage:
#   Rscript 01_run_coloc.R <exposure_file> <trait_trunk_dir> <output_file> \
#           <exposure_type> <trait_type> <exposure_N> <trait_name> \
#           [exposure_sig] [trait_sig] [min_overlap]
#
#   <exposure_type> / <trait_type> : "quant" or "cc" (case-control)
#
# Exposure columns (with header): chr_hg19 pos_hg19 effect_allele other_allele
#                                 beta standard_error effect_allele_frequency p_value
# Trait trunk columns (with header): chr pos effect_allele other_allele
#                                    beta se EAF pval N
###############################################################################

suppressPackageStartupMessages({
  library(coloc)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 7) {
  stop("Need >=7 args: exposure_file trait_trunk_dir output_file exposure_type trait_type exposure_N trait_name [exposure_sig] [trait_sig] [min_overlap]")
}
exposure_file  <- args[1]
trait_trunk_dir<- args[2]
output_file    <- args[3]
exposure_type  <- args[4]
trait_type     <- args[5]
exposure_N     <- as.numeric(args[6])
trait_name     <- args[7]
EXPOSURE_SIG   <- ifelse(length(args) >= 8,  as.numeric(args[8]),  5e-9)
TRAIT_SIG      <- ifelse(length(args) >= 9,  as.numeric(args[9]),  5e-8)
MIN_OVERLAP    <- ifelse(length(args) >= 10, as.numeric(args[10]), 50)

cat("Exposure:", exposure_file, "| Trait:", trait_name, "\n")
cat("Thresholds  exposure:", EXPOSURE_SIG, " trait:", TRAIT_SIG,
    " min overlap:", MIN_OVERLAP, "\n\n")

## ---- Read exposure ---------------------------------------------------------
exp <- fread(exposure_file, header = TRUE)
if (!all(c("chr_hg19", "pos_hg19") %in% names(exp)))
  stop("Exposure file needs chr_hg19 and pos_hg19 columns")

setnames(exp, "beta", "beta_exp")
exp[, chrpos := paste(chr_hg19, pos_hg19, sep = ":")]
exp[, EA_upper := toupper(effect_allele)]
exp[, OA_upper := toupper(other_allele)]

trunk_files <- list.files(trait_trunk_dir, pattern = "\\.txt$", full.names = TRUE)
trunk_files <- trunk_files[!grepl("summary", trunk_files)]
cat("Loci to process:", length(trunk_files), "\n")

na_row <- function(locus, n_overlap, n_exact, n_flipped,
                   n_sig_exp, n_sig_trait, status) {
  data.frame(locus = locus, n_overlap = n_overlap, n_exact = n_exact,
             n_flipped = n_flipped, n_sig_exp = n_sig_exp,
             n_sig_trait = n_sig_trait, status = status,
             PP.H0 = NA, PP.H1 = NA, PP.H2 = NA, PP.H3 = NA, PP.H4 = NA)
}

all_results <- vector("list", length(trunk_files))

for (i in seq_along(trunk_files)) {
  trunk_file <- trunk_files[i]
  locus_name <- basename(trunk_file)
  if (i %% 50 == 0) cat("  ...locus", i, "/", length(trunk_files), "\n")

  trait <- tryCatch(fread(trunk_file, header = TRUE, skip = "rsid"),
                    error = function(e) NULL)
  if (is.null(trait) || nrow(trait) == 0) {
    all_results[[i]] <- na_row(locus_name, 0, NA, NA, NA, NA, "FAILED_EMPTY_TRUNK"); next
  }

  setnames(trait, "beta", "beta_trait")
  trait[, chrpos := paste(chr, pos, sep = ":")]
  trait[, EA_upper := toupper(effect_allele)]
  trait[, OA_upper := toupper(other_allele)]

  common_pos <- intersect(exp$chrpos, trait$chrpos)
  if (length(common_pos) < MIN_OVERLAP) {
    all_results[[i]] <- na_row(locus_name, length(common_pos), NA, NA, NA, NA, "FAILED_LOW_OVERLAP"); next
  }

  exp_sub   <- exp[chrpos %in% common_pos][!duplicated(chrpos)]
  trait_sub <- trait[chrpos %in% common_pos][!duplicated(chrpos)]
  setkey(exp_sub, chrpos); setkey(trait_sub, chrpos)
  merged <- merge(exp_sub, trait_sub, by = "chrpos", suffixes = c("_m", "_t"))

  merged[, allele_match := "mismatch"]
  merged[EA_upper_m == EA_upper_t & OA_upper_m == OA_upper_t, allele_match := "exact"]
  merged[EA_upper_m == OA_upper_t & OA_upper_m == EA_upper_t, allele_match := "flipped"]
  n_exact   <- sum(merged$allele_match == "exact")
  n_flipped <- sum(merged$allele_match == "flipped")
  merged <- merged[allele_match %in% c("exact", "flipped")]

  if (nrow(merged) < MIN_OVERLAP) {
    all_results[[i]] <- na_row(locus_name, nrow(merged), n_exact, n_flipped, NA, NA, "FAILED_LOW_OVERLAP_AFTER_ALLELE"); next
  }

  # Harmonize trait beta / EAF for flipped alleles
  merged[, beta_t_harm := as.numeric(beta_trait)]
  merged[, EAF_t_harm := as.numeric(EAF)]
  merged[allele_match == "flipped", beta_t_harm := -as.numeric(beta_trait)]
  merged[allele_match == "flipped", EAF_t_harm := 1 - as.numeric(EAF)]

  n_sig_exp   <- sum(merged$p_value < EXPOSURE_SIG, na.rm = TRUE)
  n_sig_trait <- sum(as.numeric(merged$pval) < TRAIT_SIG, na.rm = TRUE)
  if (n_sig_exp < 1 || n_sig_trait < 1) {
    all_results[[i]] <- na_row(locus_name, nrow(merged), n_exact, n_flipped, n_sig_exp, n_sig_trait, "FAILED_NO_SIG_BOTH"); next
  }

  # ---- Build coloc datasets ----
  # Do NOT impute missing / out-of-range EAF. A wrong MAF distorts coloc's sdY
  # estimate (sdY is derived from MAF, N and varbeta when not supplied), so any
  # variant with EAF that is NA, <=0 or >=1 is left as an invalid MAF here and
  # dropped by the `valid` filter below rather than forced to 0.5.
  exp_eaf <- as.numeric(merged$effect_allele_frequency)
  dataset1 <- list(beta = merged$beta_exp, varbeta = merged$standard_error^2,
                   snp = merged$chrpos, position = merged$pos_hg19,
                   type = exposure_type, N = exposure_N,
                   MAF = pmin(exp_eaf, 1 - exp_eaf))
  if (exposure_type == "cc") dataset1$s <- 0.5

  trait_eaf <- as.numeric(merged$EAF_t_harm)
  dataset2 <- list(beta = merged$beta_t_harm, varbeta = as.numeric(merged$se)^2,
                   snp = merged$chrpos, position = merged$pos,
                   type = trait_type,
                   N = median(as.numeric(merged$N), na.rm = TRUE),
                   MAF = pmin(trait_eaf, 1 - trait_eaf))
  if (trait_type == "cc") dataset2$s <- 0.5

  valid <- !is.na(dataset1$beta) & !is.na(dataset1$varbeta) &
           !is.na(dataset2$beta) & !is.na(dataset2$varbeta) &
           dataset1$varbeta > 0 & dataset2$varbeta > 0 &
           !is.na(dataset1$MAF) & !is.na(dataset2$MAF) &
           dataset1$MAF > 0 & dataset2$MAF > 0
  if (sum(valid) < MIN_OVERLAP) {
    all_results[[i]] <- na_row(locus_name, sum(valid), n_exact, n_flipped, n_sig_exp, n_sig_trait, "FAILED_INVALID_DATA"); next
  }
  for (nm in c("beta","varbeta","snp","position","MAF")) {
    dataset1[[nm]] <- dataset1[[nm]][valid]
    dataset2[[nm]] <- dataset2[[nm]][valid]
  }

  res <- tryCatch(coloc.abf(dataset1, dataset2), error = function(e) NULL)
  if (is.null(res)) {
    all_results[[i]] <- na_row(locus_name, sum(valid), n_exact, n_flipped, n_sig_exp, n_sig_trait, "FAILED_COLOC_ERROR"); next
  }

  all_results[[i]] <- data.frame(
    locus = locus_name, n_overlap = sum(valid), n_exact = n_exact,
    n_flipped = n_flipped, n_sig_exp = n_sig_exp, n_sig_trait = n_sig_trait,
    status = "SUCCESS",
    PP.H0 = res$summary["PP.H0.abf"], PP.H1 = res$summary["PP.H1.abf"],
    PP.H2 = res$summary["PP.H2.abf"], PP.H3 = res$summary["PP.H3.abf"],
    PP.H4 = res$summary["PP.H4.abf"])
}

final <- do.call(rbind, all_results)
final$exposure <- basename(exposure_file)
final$trait    <- trait_name
final <- final[, c("exposure","trait","locus","n_overlap","n_exact","n_flipped",
                   "n_sig_exp","n_sig_trait","status",
                   "PP.H0","PP.H1","PP.H2","PP.H3","PP.H4")]
fwrite(final, output_file, sep = "\t")

cat("\nDone. Loci:", nrow(final),
    "| SUCCESS:", sum(final$status == "SUCCESS"),
    "| PP.H4>0.8:", sum(final$PP.H4 > 0.8, na.rm = TRUE), "\n")
cat("Output:", output_file, "\n")
