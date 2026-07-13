
# Analyze Cross-Trait Overlap for SMR Positive Features

library(dplyr)
library(readr)
library(tidyr)

setwd("/path/to/data/ukb_analysis")

# Load previous positive findings
input_file <- "comprehensive_summary/SMR_HEIDI_Association_Overlap_Positive_FDR.csv"
if (!file.exists(input_file)) stop("Input file not found!")

data <- read_csv(input_file, show_col_types = FALSE)

# Group by Feature and Omic to count traits
overlap_summary <- data %>%
  group_by(Feature, Omic) %>%
  summarise(
    N_Traits = n_distinct(Trait),
    Traits = paste(sort(unique(Trait)), collapse = ", "),
    .groups = "drop"
  ) %>%
  arrange(desc(N_Traits), Feature)

# Filter for multi-trait hits (N > 1)
multi_trait <- overlap_summary %>% filter(N_Traits > 1)

# Save result
write_csv(multi_trait, "comprehensive_summary/Cross_Trait_SMR_Overlap.csv")

# Print summary
cat("\n================================================================================\n")
cat("CROSS-TRAIT OVERLAP SUMMARY (SMR+HEIDI+FDR)\n")
cat("================================================================================\n")

cat("Total unique features with multi-trait overlap:", nrow(multi_trait), "\n\n")

cat("Top multi-trait features:\n")
print(head(multi_trait, 30))

# Break down by Omic
cat("\nMetabolomics multi-trait count:", sum(multi_trait$Omic == "metabolomics"), "\n")
cat("Proteomics multi-trait count:", sum(multi_trait$Omic == "proteomics"), "\n")
