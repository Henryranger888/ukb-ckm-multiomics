# Shared Tier 1 links and hub scores for Figure 5A and 5B

trait_to_domain <- c(
  LDL = "Metabolic", HDL = "Metabolic", TG = "Metabolic",
  eGFR = "Kidney", T2DM = "Metabolic", BMI = "Metabolic",
  DBP = "Cardiovascular", SBP = "Cardiovascular", CAD = "Cardiovascular"
)

trait_to_category <- c(
  LDL = "Lipid", HDL = "Lipid", TG = "Lipid",
  eGFR = "Kidney", T2DM = "Glycemic", BMI = "Glycemic",
  DBP = "BP", SBP = "BP", CAD = "BP"
)

read_hub_links <- function(path) {
  # The tier3 flag in the input file denotes manuscript Tier 1.
  links <- read.csv(path) %>%
    filter(omic_type == "proteomics", toupper(tier3) == "TRUE",
           pass_both_heidi_p > 0.01) %>%
    transmute(protein = feature, trait, p_smr = pass_both_smr_p,
              domain = trait_to_domain[trait], category = trait_to_category[trait])

  if (anyNA(links) || any(links$protein == "") || any(links$p_smr <= 0 | links$p_smr > 1)) {
    stop("Check the protein names, trait labels and SMR P values.")
  }
  if (anyDuplicated(links[c("protein", "trait")])) {
    stop("Supply one representative lead per Tier 1 protein-trait pair.")
  }

  links <- links %>% group_by(protein) %>% filter(n_distinct(trait) >= 2) %>% ungroup()
  if (!nrow(links)) stop("No multi-trait proteins found.")
  links
}

compute_hubs <- function(links) {
  # Sum evidence within each category before applying the log transform.
  categories <- links %>%
    group_by(protein, domain, category) %>%
    summarise(edges = n(), S = sum(-log10(p_smr)), .groups = "drop") %>%
    mutate(strength = if_else(category == "Lipid", 0.25, 1) * log1p(S))

  # Each represented domain and each category contribute two points.
  domains <- categories %>%
    group_by(protein, domain) %>%
    summarise(TD = n(), SS = sum(strength), edges = sum(edges), .groups = "drop") %>%
    mutate(EE = pmin(edges, if_else(domain == "Metabolic", 2, 1)),
           Hub_dom = 2 + 2 * TD + SS + 0.2 * EE)

  scores <- domains %>%
    group_by(protein) %>%
    summarise(DD = n(), TD = sum(TD), EE = sum(EE), SS = sum(SS),
              bar_total = sum(Hub_dom), .groups = "drop") %>%
    mutate(Hub = 2 * DD + 2 * TD + SS + 0.2 * EE) %>%
    arrange(desc(Hub), protein)

  stopifnot(all(abs(scores$bar_total - scores$Hub) < 1e-10))

  strengths <- categories %>%
    group_by(protein) %>%
    summarise(S_Kidney = sum(S[category == "Kidney"]),
              S_Glycemic = sum(S[category == "Glycemic"]),
              S_BP = sum(S[category == "BP"]),
              S_Lipid = sum(S[category == "Lipid"]), .groups = "drop")

  scores <- scores %>%
    left_join(strengths, by = "protein") %>%
    select(protein, DD, TD, EE, S_Kidney, S_Glycemic, S_BP, S_Lipid, SS, Hub)

  list(scores = scores, contributions = select(domains, protein, domain, Hub_dom))
}
