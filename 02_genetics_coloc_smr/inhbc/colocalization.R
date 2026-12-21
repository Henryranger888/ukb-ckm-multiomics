# Three-trait moloc (S41) and pairwise LD masking (S44A)
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) || length(args) > 2) {
  stop("Usage: Rscript colocalization.R output_dir [path/to/functions_moloc.R]")
}
out <- args[[1]]
if (length(args) == 2) {
  source(args[[2]])
} else {
  moloc_test <- moloc::moloc_test
}
suppressPackageStartupMessages(library(coloc))
traits <- c("inhbc", "ldl", "egfr")

# S41 uses the shared rsIDs in the regional summaries, independently of LD.
read_trait <- function(trait) {
  d <- read.csv(file.path(out, paste0(trait, "_region.csv")), na.strings = c("", "NA"))
  d <- d[!is.na(d$rs) & !duplicated(d$rs), ]
  rownames(d) <- d$rs
  d
}

regional <- lapply(traits, read_trait)
common <- Reduce(intersect, lapply(regional, rownames))
protein <- regional[[1]][common, ]
aligned <- lapply(regional, function(d) {
  x <- d[common, ]
  same <- x$a0 == protein$a0 & x$a1 == protein$a1
  flip <- x$a0 == protein$a1 & x$a1 == protein$a0
  x$beta[flip] <- -x$beta[flip]
  x <- x[same | flip, c("rs", "beta", "se", "maf", "n")]
  names(x) <- c("SNP", "BETA", "SE", "MAF", "N")
  x
})
shared <- Reduce(intersect, lapply(aligned, rownames))
if (!length(shared)) stop("No allele-matched rsIDs for moloc")
frames <- lapply(aligned, function(d) d[shared, ])
fit <- moloc_test(frames, prior_var = c(0.01, 0.1, 0.5), priors = c(1e-4, 1e-6, 1e-7))
post <- fit$priors_lkl_ppa
summary_table <- data.frame(configuration = rownames(post), n = length(shared), PPA = post$PPA)
write.csv(summary_table[order(-summary_table$PPA), ], file.path(out, "moloc.csv"), row.names = FALSE)

# S44A uses a separate position, allele, rsID and frequency match to the LD panel.
d <- read.csv(file.path(out, "matched.csv"))
r <- as.matrix(read.csv(file.path(out, "ld.csv.gz"), row.names = 1, check.names = FALSE))
stopifnot(identical(d$snp, colnames(r)), identical(d$snp, rownames(r)), !anyDuplicated(d$snp))
sets <- list(
  "All matched" = rep(TRUE, nrow(d)),
  "Sample size >=80%" = d$ldl_n >= 0.8 * max(d$ldl_n) & d$egfr_n >= 0.8 * max(d$egfr_n),
  "Non-palindromic" = !as.logical(d$palindromic)
)

make_dataset <- function(trait, x, ld) {
  col <- function(field) x[[paste(trait, field, sep = "_")]]
  n <- col("n")
  af <- col("af")
  se <- col("se")
  list(
    snp = x$snp, beta = col("beta"), varbeta = se^2, MAF = pmin(af, 1 - af),
    type = "quant", LD = ld, N = median(n), sdY = median(sqrt(n * 2 * af * (1 - af)) * se)
  )
}

results <- list()
for (group in names(sets)) {
  keep <- sets[[group]]
  ld <- r[keep, keep]
  datasets <- lapply(traits, make_dataset, x = d[keep, ], ld = (ld + t(ld)) / 2)
  names(datasets) <- traits
  for (pair in combn(traits, 2, simplify = FALSE)) {
    for (cutoff in c(0.01, 0.05, 0.10)) {
      for (prior in c(1e-6, 5e-6, 1e-5)) {
        signals <- coloc.signals(
          datasets[[pair[1]]], datasets[[pair[2]]], method = "mask", mode = "allbutone",
          r2thr = cutoff, pthr = 5e-8, maxhits = 10, p1 = 1e-4, p2 = 1e-4, p12 = prior
        )
        s <- signals$summary
        if (is.null(s) || !nrow(s)) stop("No signal pair for ", paste(pair, collapse = " / "))
        # Select the strongest marginal signal in each trait independently of PP.H4.
        lead <- abs(s$hit1.margz) == max(abs(s$hit1.margz)) &
                abs(s$hit2.margz) == max(abs(s$hit2.margz))
        stopifnot(sum(lead) == 1)
        results[[length(results) + 1]] <- data.frame(
          set = group, n = sum(keep), r2 = cutoff, p12 = prior,
          trait1 = pair[1], trait2 = pair[2], signals1 = length(unique(s$hit1)),
          signals2 = length(unique(s$hit2)), lead1 = s$hit1[lead], lead2 = s$hit2[lead],
          PP.H4 = s$PP.H4.abf[lead]
        )
      }
    }
  }
}
write.csv(do.call(rbind, results), file.path(out, "masking.csv"), row.names = FALSE)
