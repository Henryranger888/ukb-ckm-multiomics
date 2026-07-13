# Analyze Overlap between SMR/HEIDI and Association Results
# Using FDR correction for Association P-values

library(dplyr)
library(readr)

# Set paths
smr_dir <- "/path/to/data/ukb_analysis/check_smr"
work_dir <- "/path/to/data/ukb_analysis"
setwd(work_dir)

# Traits to analyze
traits <- c("CAD", "T2DM", "BMI", "LDL", "HDL", "TG", "SBP", "DBP", "eGFR")
trait_map <- list(
  "CAD" = "CAD",
  "T2DM" = "T2DM",
  "BMI" = "BMI",
  "LDL" = "LDL",
  "HDL" = "HDL",
  "TG" = "TG",
  "SBP" = "SBP",
  "DBP" = "DBP",
  "eGFR" = "eGFR_Slope"
)

# Load Comprehensive Tables
message("Loading comprehensive tables...")
metab_comp <- read_csv("comprehensive_summary/Comprehensive_Table_metabolomics.csv", show_col_types = FALSE)
prot_comp <- read_csv("comprehensive_summary/Comprehensive_Table_proteomics.csv", show_col_types = FALSE)

# Convert Feature columns to lowercase for easier matching
metab_comp$Feature_Lower <- tolower(metab_comp$Feature)
prot_comp$Feature_Lower <- tolower(prot_comp$Feature)

# Helper to clean P-values (handle < 1e-300 strings)
clean_p <- function(x) {
  if (is.numeric(x)) return(x)
  x_clean <- suppressWarnings(as.numeric(x))
  # Check for scientific notation strings like "< 1e-300"
  indices <- grep("<", x)
  if (length(indices) > 0) {
    x_clean[indices] <- 1e-300 # Impute extremely small p-value
  }
  return(x_clean)
}

process_omic <- function(omic_type) {
  comp_table <- if (omic_type == "metabolomics") metab_comp else prot_comp
  suffix <- if (omic_type == "metabolomics") "mGWAS.tsv" else "pGWAS.tsv"
  
  results <- list()
  
  for (trait in traits) {
    smr_file <- file.path(smr_dir, paste0(trait, "_", suffix))
    if (!file.exists(smr_file)) next
    
    # Read SMR results
    smr_data <- read_tsv(smr_file, show_col_types = FALSE)
    
    # Filter for SMR SUCCESS AND HEIDI PASS
    smr_pass <- smr_data %>% filter(SMR_Status == "SUCCESS" & HEIDI_Status == "PASS_HEIDI")
    if (nrow(smr_pass) == 0) next
    
    # Deduplicate: Keep best SMR_p per Feature
    feat_col <- colnames(smr_pass)[1] # Metabolite or Gene
    smr_pass <- smr_pass %>%
      group_by(across(all_of(feat_col))) %>%
      slice_min(order_by = SMR_p_SMR, n = 1, with_ties = FALSE) %>%
      ungroup()
    
    # Get Association P-values and calculate FDR for this trait
    trait_comp_name <- trait_map[[trait]]
    p_col <- paste0(trait_comp_name, "_P")
    
    if (p_col %in% colnames(comp_table)) {
      # Extract raw P-values
      raw_p <- clean_p(comp_table[[p_col]])
      
      # Calculate FDR
      fdr <- p.adjust(raw_p, method = "fdr")
      
      # Create a mini lookup table for this trait
      # Use Feature_Lower for matching
      trait_lookup <- data.frame(
        Feature_Lower = comp_table$Feature_Lower,
        Assoc_P = raw_p,
        Assoc_FDR = fdr,
        stringsAsFactors = FALSE
      )
      
      # Check overlap
      for (i in 1:nrow(smr_pass)) {
        feature <- smr_pass[[feat_col]][i]
        smr_p <- smr_pass$SMR_p_SMR[i]
        heidi_p <- smr_pass$SMR_p_HEIDI[i]
        heidi_status <- smr_pass$HEIDI_Status[i]
        
        # Match
        match_idx <- which(trait_lookup$Feature_Lower == tolower(feature))
        
        if (length(match_idx) > 0) {
          # Use first match if multiple (shouldn't be, but safe)
          idx <- match_idx[1]
          assoc_p <- trait_lookup$Assoc_P[idx]
          assoc_fdr <- trait_lookup$Assoc_FDR[idx]
          
          # Check FDR Significance
          if (!is.na(assoc_fdr) && assoc_fdr < 0.05) {
            results[[length(results) + 1]] <- data.frame(
              Trait = trait,
              Feature = feature,
              Omic = omic_type,
              SMR_P = smr_p,
              HEIDI_P = heidi_p,
              HEIDI_Status = heidi_status,
              Assoc_P = assoc_p,
              Assoc_FDR = assoc_fdr,
              Pass_Both = TRUE
            )
          }
        }
      }
    }
  }
  
  if (length(results) > 0) do.call(rbind, results) else NULL
}

# Run analysis
cat("\nAnalyzing Metabolomics...\n")
metab_res <- process_omic("metabolomics")
if (!is.null(metab_res)) cat("Found", nrow(metab_res), "overlapping significant features (FDR < 0.05).\n") else cat("None found.\n")

cat("\nAnalyzing Proteomics...\n")
prot_res <- process_omic("proteomics")
if (!is.null(prot_res)) cat("Found", nrow(prot_res), "overlapping significant features (FDR < 0.05).\n") else cat("None found.\n")

# Combine
all_res <- rbind(metab_res, prot_res)

if (!is.null(all_res) && nrow(all_res) > 0) {
  write_csv(all_res, "comprehensive_summary/SMR_HEIDI_Association_Overlap_Positive_FDR.csv")
  
  cat("\n================================================================================\n")
  cat("POSITIVE FINDINGS (SMR+HEIDI Pass + Association FDR < 0.05)\n")
  cat("================================================================================\n")
  
  # Format specific columns for printing
  print_df <- all_res %>% 
    select(Trait, Feature, Omic, SMR_P, HEIDI_Status, Assoc_P, Assoc_FDR) %>%
    arrange(Trait, Omic, SMR_P)
    
  print.data.frame(head(print_df, 50))
  
  cat("\nSaved full list to: comprehensive_summary/SMR_HEIDI_Association_Overlap_Positive_FDR.csv\n")
} else {
  cat("No overlapping features found.\n")
}
