# Figure 5B: Domain-Decomposed Hub Score - Multi-Trait Proteins
# Formula: Hub = 2*DD + 2*TD + SS + 0.2*EE
# SS = log(1+S_Kidney) + log(1+S_Glycemic) + log(1+S_BP) + 0.25*log(1+S_Lipid)
# No hard cap on S, just log transformation with Lipid downweighted

library(ggplot2)
library(dplyr)
library(tidyr)

setwd("/path/to/data/ukb_analysis")

# ====================
# LOAD AND FILTER DATA
# ====================
tier3 <- read.csv("comprehensive_summary/tier3_heidi_pass.csv")

df <- tier3 %>% 
  filter(omic_type == "proteomics", tier3 == "True") %>%
  select(feature, trait, pass_both_smr_p, pass_both_heidi_p) %>%
  filter(pass_both_heidi_p >= 0.01)

# Domain mapping
domain_map <- data.frame(
  trait = c("eGFR", "CAD", "SBP", "DBP", "LDL", "HDL", "TG", "BMI", "T2DM"),
  domain = c("Kidney", "Cardiovascular", "Cardiovascular", "Cardiovascular",
             "Metabolic", "Metabolic", "Metabolic", "Metabolic", "Metabolic")
)

# Trait category mapping
trait_category_map <- data.frame(
  trait = c("eGFR", "CAD", "SBP", "DBP", "LDL", "HDL", "TG", "BMI", "T2DM"),
  category = c("Kidney", "BP", "BP", "BP", "Lipid", "Lipid", "Lipid", "Glycemic", "Glycemic")
)

df <- df %>% 
  left_join(domain_map, by = "trait") %>%
  left_join(trait_category_map, by = "trait") %>%
  rename(protein = feature, p_smr = pass_both_smr_p)

# ====================
# IDENTIFY MULTI-TRAIT PROTEINS
# ====================
multi_trait_proteins <- df %>% count(protein) %>% filter(n >= 2) %>% pull(protein)
cat("Multi-trait proteins:", length(multi_trait_proteins), "\n")

# ====================
# COMPUTE HUB SCORES
# ====================
compute_hub <- function(df, proteins) {
  results <- list()
  
  for (prot in proteins) {
    pdata <- df %>% filter(protein == prot)
    
    # DD: number of domains
    DD <- length(unique(pdata$domain))
    
    # TD: number of categories
    TD <- length(unique(pdata$category))
    
    # EE: edges with caps
    EE <- 0
    for (dom in c("Kidney", "Metabolic", "Cardiovascular")) {
      domdata <- pdata %>% filter(domain == dom)
      if (nrow(domdata) > 0) {
        edge_cap <- case_when(dom == "Metabolic" ~ 2, TRUE ~ 1)
        EE <- EE + min(nrow(domdata), edge_cap)
      }
    }
    
    # S per category (no cap, just sum of strengths)
    S_Kidney <- sum(-log10(pdata$p_smr[pdata$category == "Kidney"]))
    S_Glycemic <- sum(-log10(pdata$p_smr[pdata$category == "Glycemic"]))
    S_BP <- sum(-log10(pdata$p_smr[pdata$category == "BP"]))
    S_Lipid <- sum(-log10(pdata$p_smr[pdata$category == "Lipid"]))
    
    # SS: no hard cap, Lipid downweighted
    SS <- log(1 + S_Kidney) + log(1 + S_Glycemic) + log(1 + S_BP) + 0.25 * log(1 + S_Lipid)
    
    # Hub = 2*DD + 2*TD + SS + 0.2*EE
    Hub <- 2 * DD + 2 * TD + SS + 0.2 * EE
    
    results[[prot]] <- data.frame(
      protein = prot,
      DD = DD, TD = TD, EE = EE,
      S_Kidney = round(S_Kidney, 2),
      S_Glycemic = round(S_Glycemic, 2),
      S_BP = round(S_BP, 2),
      S_Lipid = round(S_Lipid, 2),
      SS = round(SS, 3),
      Hub = round(Hub, 3)
    )
  }
  
  bind_rows(results) %>% arrange(desc(Hub))
}

hub_df <- compute_hub(df, multi_trait_proteins)

cat("\n=== HUB SCORES ===\n")
cat("Hub = 2*DD + 2*TD + SS + 0.2*EE\n")
cat("SS = log(1+S_Kidney) + log(1+S_Glycemic) + log(1+S_BP) + 0.25*log(1+S_Lipid)\n\n")
print(hub_df)

# ====================
# DOMAIN CONTRIBUTIONS FOR PLOTTING
# ====================
compute_plot_data <- function(df, proteins, hub_df) {
  results <- list()
  
  for (prot in proteins) {
    pdata <- df %>% filter(protein == prot)
    hub_row <- hub_df %>% filter(protein == prot)
    
    for (dom in c("Kidney", "Metabolic", "Cardiovascular")) {
      domdata <- pdata %>% filter(domain == dom)
      if (nrow(domdata) > 0) {
        edge_cap <- case_when(dom == "Metabolic" ~ 2, TRUE ~ 1)
        E_dom <- min(nrow(domdata), edge_cap)
        
        # SS contribution from this domain's categories
        SS_dom <- 0
        for (cat in unique(domdata$category)) {
          S_cat <- sum(-log10(domdata$p_smr[domdata$category == cat]))
          w_cat <- if (cat == "Lipid") 0.25 else 1
          SS_dom <- SS_dom + w_cat * log(1 + S_cat)
        }
        
        DD_contrib <- 2 / hub_row$DD
        EE_contrib <- 0.2 * E_dom
        Hub_dom <- DD_contrib + EE_contrib + SS_dom
        
        results[[paste(prot, dom, sep = "_")]] <- data.frame(
          protein = prot, domain = dom, Hub_dom = round(Hub_dom, 3)
        )
      }
    }
  }
  bind_rows(results)
}

plot_data <- compute_plot_data(df, multi_trait_proteins, hub_df)

# ====================
# BUILD PLOT
# ====================
plot_df <- plot_data %>%
  left_join(hub_df %>% select(protein, Hub), by = "protein") %>%
  mutate(
    protein = factor(protein, levels = rev(hub_df$protein)),
    domain = factor(domain, levels = c("Kidney", "Metabolic", "Cardiovascular"))
  )

domain_colors <- c("Kidney" = "#27AE60", "Metabolic" = "#3498DB", "Cardiovascular" = "#E74C3C")

p <- ggplot(plot_df, aes(x = Hub_dom, y = protein, fill = domain)) +
  geom_bar(stat = "identity", position = position_stack(reverse = TRUE),
           width = 0.7, color = "white", linewidth = 0.2) +
  scale_fill_manual(values = domain_colors, name = "Domain", drop = FALSE) +
  theme_classic(base_family = "Helvetica", base_size = 11) +
  theme(
    axis.text.y = element_text(face = "bold", size = 9, color = "grey20"),
    axis.text.x = element_text(size = 9, color = "grey30"),
    axis.title.x = element_text(size = 10, margin = margin(t = 8)),
    axis.title.y = element_blank(),
    axis.line = element_line(color = "grey50", linewidth = 0.3),
    plot.title = element_text(size = 11, face = "bold", margin = margin(b = 4)),
    plot.subtitle = element_text(size = 9, color = "grey40", margin = margin(b = 8)),
    legend.position = "bottom",
    plot.margin = margin(15, 15, 10, 10)
  ) +
  labs(
    title = NULL,
    subtitle = NULL,
    x = "Hub score (domain contribution)"
  ) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  guides(fill = guide_legend(nrow = 1))

# ====================
# SAVE
# ====================
dir.create("figure5", showWarnings = FALSE)
pdf("figure5/figure5B.pdf", width = 7, height = 5.5); print(p); dev.off()
png("figure5/figure5B.png", width = 7, height = 5.5, units = "in", res = 600); print(p); dev.off()
write.csv(hub_df, "figure5/hub_scores_multi_trait.csv", row.names = FALSE)

cat("\nSaved: figure5/figure5B.pdf, figure5B.png, hub_scores_multi_trait.csv\n")
