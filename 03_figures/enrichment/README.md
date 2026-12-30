# Protein overlap, enrichment and SMR heatmap

Rebuild Supplementary Figures 1 and 5 and both panels of Figure 6 from aggregate association results. All tests run locally. Keep the input and output directories outside the code repository.

```sh
python3 -B 03_figures/enrichment/reproduce.py "$INPUTS" "$OUTPUTS"
```

By default this writes vector PDFs, 600 dpi PNGs and CSV tables. Append `--dpi 150` for lower-resolution PNG previews. The command needs Python 3, NumPy, pandas, Matplotlib, SciPy with `false_discovery_control`, and Rscript with the packages below. The reference run used Python 3.14.2, NumPy 2.4.0, pandas 2.3.3, SciPy 1.17.0 and Matplotlib 3.10.8. The R environment used R 4.5.1, clusterProfiler 4.18.4, org.Hs.eg.db 3.22.0, GO.db 3.22.0, AnnotationDbi 1.72.0, VennDiagram 1.8.2, ragg 1.5.0 and futile.logger 1.4.9. Fonts and PDF metadata can differ by platform.

## Local inputs

| Filename | Required data |
|---|---|
| `clinical.csv` | One row per measured protein and clinical trait, containing `feature` (gene symbol), `trait`, and numeric `q` from the full trait screen. For `Kidney` also include `beta` (log hazard ratio) or `hr`. Other traits do not require effect estimates. |
| `protein_loci.csv` | One row per protein–trait–lead position as in `lead_evidence.csv`. Use `feature`, `trait`, `chrom`, `pos`, `pp_h4`, `smr_p`, `heidi_p`. Chromosomes are numeric, coordinates GRCh37. Missing test results stay blank. Supply all colocalized loci, including HEIDI failures. |
| `kegg_link_hsa_pathway.tsv` | Frozen human pathway–gene map, two tab-separated columns without headers, pathway followed by gene. KEGG REST endpoint `link/hsa/pathway`. |
| `kegg_list_pathway_hsa.tsv` | Matching human pathway identifiers and names from `list/pathway/hsa`, tab-separated without headers. |

An optional `omic_type` column is filtered to `proteomics`. For the clinical file include all 12 endpoints in the same protein panel. Their names are `BMI`, `HDL`, `LDL`, `TG`, `SBP`, `DBP`, `CAD`, `T2DM`, `Baseline_eGFR`, `UACR`, `eGFR_Slope`, and `Kidney`. The genetic inputs replace the four renal phenotypes with one `eGFR` trait. Use the same protein symbols and the same clinical specification across the inputs and the evidence tiers.

For exact annotation replication use the original local KEGG snapshots. SHA-256 checksums are `100304bf7ed2d655dbaab82be67f98f5209948c919a2f19e351fbf02b873c78a` for the pathway–gene map and `9f7233e5aeb75087a33a265905992ca580f83f263985e5d289559aa089851c3a` for the names. Updated annotations can change the tested terms, background and adjusted values. No clinical data or annotation maps are bundled here.

## Selection and testing

- **Supplementary Figure 1.** A protein must have q < 0.05 for every trait in a group. Groups are baseline kidney (eGFR and UACR), longitudinal kidney (eGFR slope and kidney events), lipids (HDL-C, LDL-C and triglycerides) and blood pressure (SBP and DBP). The Venn diagram gives mutually exclusive counts. The region outside all four sets is included in the CSV.
- **Supplementary Figure 5.** Use all proteins associated with composite kidney events at q < 0.05, then split by positive or negative log hazard ratio. These groups address event risk. There is no slope-only contrast.
- **Figure 6.** Retain non-MHC leads with PP.H4 > 0.8. Exclude chr6 positions 25,500,000 through 34,000,000 inclusive. Clinical q < 0.05 is required. Either longitudinal kidney phenotype qualifies for eGFR. Tier 1 requires SMR P < 0.05 and HEIDI P > 0.01 at the same lead. For 6A, each protein with at least two distinct Tier 1 traits enters the multi-trait group once, regardless of domain. Other proteins enter their single domain. For 6B, show proteins with at least one Tier 1 link. Additional cells with clinical support, significant SMR and failed HEIDI remain visible. Prefer a passing lead, then lower SMR P, higher PP.H4 and earlier coordinate. Traits occupy rows, proteins occupy columns, and red labels mark multi-trait proteins. Color intensity is capped at −log₁₀(SMR P) = 50.
- **Overrepresentation.** Map panel symbols to unique Entrez IDs using org.Hs.eg.db. For GO biological process and molecular function use GOALL, including ancestor annotations. For KEGG use annotated human pathways. The primary background contains measured genes annotated in each collection. The sensitivity analysis uses all genes annotated in the same collection. Count each gene once per term. The one-sided hypergeometric test in clusterProfiler covers terms with 10–500 genes in the specified background and at least one query gene. Adjust P values by Benjamini–Hochberg separately in every figure, group, background and collection. Here q denotes the adjusted P value, stored as `p.adjust`.
- **Display.** Both enrichment plots show the measured-panel analysis. Supplementary Figure 5 displays up to five terms with q < 0.05 per group ranked by q, then nominal P, then identifier. Figure 6A displays the leading term in each collection per group, irrespective of significance, with the same tie breaks. Dashed lines mark q = 0.05. Point area is proportional to gene count. GO biological process is blue. In Figure 6A molecular function is yellow and KEGG is orange. In Supplementary Figure 5 they are orange and green, respectively.

## Tables and independent checks

The `tables` folder contains `S5_Panel.csv`, `6A_Panel.csv` and their `_Default.csv` sensitivity counterparts, including nonsignificant terms. Every row gives nominal and adjusted P values, query and background ratios, contributing Entrez IDs and gene symbols. `Count` is the number of query genes in the term. The numeric denominator columns are `n_query` and `n_background`. The term size in that background is `term_background`. Fold enrichment is the query proportion divided by the background proportion.

`background_genes.csv` contains all annotated background genes per collection, with the measured subset flagged in `Panel`. Use `protein_mapping.csv` to inspect unmapped assays and `input_groups.csv` for the complete protein lists before mapping. `displayed_terms.csv` identifies the exact plotted terms. `summary.csv` gives group sizes, denominators, numbers tested and significant counts by family.

`validate.py` checks every hypergeometric tail and BH adjustment independently using SciPy, compares gene counts and symbols to the query and background, and checks the overlap and heatmap rules. It writes `validation.txt`. The input hashes and R package versions are recorded alongside the tables.
