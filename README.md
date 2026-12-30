# UK Biobank CKM Multi-Omics Analysis

Analysis code for a UK Biobank (UKB) study of the **plasma proteome (Olink)**,
**NMR metabolome** and cardiovascular–kidney–metabolic (CKM) traits, with
external validation of selected protein associations in **ARIC**.

```
association ──► genetics (coloc / SMR) ──► figures
 (linear/Cox)     (SMR/HEIDI, cross-trait)    (R / Python)
```

> **Data availability.** This repository contains code only. UKB data are
> available to approved researchers through the [UK Biobank Access Management
> System](https://www.ukbiobank.ac.uk/). Individual-level ARIC data require
> approval by the NHLBI Data Access Committee through [dbGaP](https://www.ncbi.nlm.nih.gov/gap/).
> Use local data paths and keep all participant records outside the repository.

---

## Repository layout

| Stage | Directory | What it does |
|------|-----------|--------------|
| 1 | [`01_association_analysis/`](01_association_analysis) | UKB kidney outcomes, linear and Cox models, ARIC validation — Python |
| 2 | [`02_genetics_coloc_smr/`](02_genetics_coloc_smr) | Colocalization, SMR/HEIDI, evidence tiers and LD sensitivity analyses — R / Python / Bash |
| 3 | [`03_figures/`](03_figures) | Manuscript figures — R / Python |

### 1 · Association analysis (Python)

See [UKB model inputs and analysis rules](01_association_analysis/README.md).
Every UKB screen uses sex, baseline age and the first ten genetic PCs. In
Olink, use separate indicators for former smoking, current smoking and
declining to answer, with never smoking as reference. Exclude blanks in
Olink. In NMR, omit smoking from both eligibility and adjustment. Use
recruitment UACR only. The panel driver takes measured LDL-C, SBP and
DBP plus treatment flags and applies the specified adjustments once.

- [CAD](01_association_analysis/cad.py) derives incident CAD and censoring.
- [Kidney endpoints](01_association_analysis/kidney) cover slope, the
  composite event, and the subgroup without baseline CKD.
- [Diabetes](01_association_analysis/diabetes) is included in the full panel.
  E11 dates in the supplied risk sets remain provisional. Rebuilding eligibility
  requires first-occurrence dates keyed directly to participants in the same release.
- The primary Cox estimates use unpenalized partial likelihood with Efron
  ties. Linear fits use a ridge penalty of 0.01. Apply Benjamini–Hochberg
  correction separately to the complete screen for each outcome and panel.
- [ARIC](01_association_analysis/aric) supplies external clinical validation.

### 2 · Genetics (R / Python / Bash)

- `01_run_coloc.R` harmonizes alleles and runs `coloc.abf` across trait loci.
- `03_run_smr_exposure.sh` runs SMR and HEIDI at colocalized loci.
- `build_tier_list.py` combines the clinical and genetic results. Its
  `tier3_heidi_pass.csv` and `tier3` flag retain the figure scripts’ naming
  for **manuscript Tier 1**.
- [`inhbc/`](02_genetics_coloc_smr/inhbc) performs three-trait colocalization,
  LD masking and LD pruning for Supplementary Tables S41 and S44.
- `analyze_smr_heidi_overlap.R` and `analyze_cross_trait.R` summarize overlap
  and cross-trait sharing.

See the [genetics workflow](02_genetics_coloc_smr) for SMR settings, the
server-based trans-pQTL analysis and the evidence criteria.

### 3 · Figures (R / Python)

[panel_figures.py](03_figures/panel_figures.py) supplies diagnostic summaries of Figures 1–3,
5A–B, 7 and Supplementary Figure 6 from the assembled clinical and genetic tables. Figure 7 uses
the representative colocalization lead for each link. The [enrichment
workflow](03_figures/enrichment) produces Figure 6 and Supplementary
Figures 1 and 5, including all tested terms and their backgrounds.

Figures 1–3, 5 and 6 were assembled in BioRender. Use `figure2/clinical_panels.R` for
the paired panels in Figures 2–3, `figure5/5c/figure_5.R` for the forest plots and
`enrichment/reproduce.py` for the Figure 6A panel. Supplementary Figure 6 shows
the top-five frequencies in `figure5/hub_stability.csv`. The diagnostic summary
also shows rank intervals. Additional standalone scripts follow.

| Folder | Figure | Script(s) |
|--------|--------|-----------|
| `figure2/` | Miami plots, Figures 2C–H and 3A–D | `figure_2.R` |
| `figure3/` | Baseline eGFR and UACR, Figure 2A–B | `figure_3.R` |
| `figure4/` | INHBC regional plots and effect scatterplots, Figure 4A–C | `figure_4.py`, `figure_4.R` |
| `figure5/5a/` | Cross-trait protein network, Figure 5A | `figure_5.R` |
| `figure5/5b/` | Hub scores by domain, Figure 5B | `figure_5.R`, `weight_perturbation.py` |
| `figure5/5c/` | CTSB and INHBC forest plots, Figure 5C–D | `figure_5.R` |
| `figure6/` | Protein–trait heatmap, Figure 6B | `figure_6.R` |
| `figure7/` | PhenoGram trait–chromosome plot, Figure 7 | `figure_7.R` |

The individual R scripts for Figures 5A and 5B share [`hub_scores.R`](03_figures/figure5/hub_scores.R).
Both read `tier1.csv` in the assembled tables directory or the standalone
`comprehensive_summary/tier3_heidi_pass.csv` under the data root,
with one representative lead per protein–trait pair. The input flag `tier3`
denotes manuscript Tier 1. Both panels include proteins linked to at least two traits.

The score is `2 × DD + 2 × TD + SS + 0.2 × EE`. DD counts CKM domains
and TD counts trait categories (kidney, blood pressure/CAD, lipids,
glycemia/adiposity). For each category, sum −log₁₀(P_SMR) across links
and take ln(1 + sum). SS adds these terms with weight 0.25 for lipids
and 1 otherwise. EE counts links up to two in the metabolic domain and
one in each other domain.

For the standalone workflow, run `5b/figure_5.R` before `5b/weight_perturbation.py`. The latter varies
the four component weights independently over 5,000 uniform draws on [0, 1],
keeping the lipid weight, log transform and edge caps fixed. All three scripts
accept the data root as their first argument.

Figure 6B reads `lead_evidence.csv` in the assembled tables or in `comprehensive_summary` from the standalone tier builder.
Run `Rscript 03_figures/figure6/figure_6.R /path/to/data/ukb_analysis` to
write the heatmap to `forest_plots/`.

---

## Requirements

- **Python 3.14** — see [`requirements.txt`](requirements.txt)
  (pandas, numpy, scipy, statsmodels, lifelines, matplotlib, requests, pyarrow)
- A C++17 compiler for the fast Cox solver
- **R ≥ 4.3** — tidyverse, data.table, coloc, cowplot, patchwork, ggrepel, ggnewscale and moloc for S41
- PLINK reference files and the [SMR](https://yanglab.westlake.edu.cn/software/smr/) executable for genetic follow-up

Install Poppler (`pdftoppm`) to render the Figure 7 PDF as a PNG.

### Setup

```bash
# Conda (Python + R together)
conda env create -f environment.yml
conda activate ukb-ckm-multiomics

# or Python only
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```

Install `coloc` in R with `install.packages("coloc")`. The
[INHBC instructions](02_genetics_coloc_smr/inhbc) give the exact R package
versions and moloc source used for the sensitivity analyses.

---

## Reproducing the tables

Use local paths outside this checkout. Run these commands from the repository
root. The table pipeline starts with protected, QC-processed marker matrices
and risk sets plus the previously estimated genetic and ARIC data.

```bash
python 01_association_analysis/run_panel.py "$PREPARED" "$OUT/screens"
python 01_association_analysis/sensitivity.py "$OUT/screens" "$OUT/comparisons"
python 02_genetics_coloc_smr/assemble.py "$OUT/screens" "$INPUTS" "$OUT/tables"
python 03_figures/panel_figures.py "$OUT/screens" "$OUT/tables" "$OUT/figures"
Rscript 03_figures/figure2/clinical_panels.R "$OUT/screens" "$OUT/tables" "$OUT/panels"
Rscript 03_figures/figure5/5a/figure_5.R "$OUT/tables"
Rscript 03_figures/figure5/5b/figure_5.R "$OUT/tables"
Rscript 03_figures/figure5/5c/figure_5.R "$OUT/tables" "$SMR"
Rscript 03_figures/figure6/figure_6.R "$OUT/tables"
Rscript 03_figures/figure7/figure_7.R "$OUT/tables"
cp "$INPUTS"/kegg_*.tsv "$OUT/tables/enrichment_inputs/"
python 03_figures/enrichment/reproduce.py "$OUT/tables/enrichment_inputs" "$OUT/enrichment"
```

- `PREPARED` contains the files in the [clinical guide](01_association_analysis).
  If the panel results already exist, start with `assemble.py` and use a fresh
  output directory. Assembly includes S17, S18 and the T2DM genetic leads
  in the tiers, hub scores, external comparisons and enrichment inputs.
  See the [source checks](01_association_analysis/diabetes) for linkage and timing checks.
- `INPUTS/leads.csv` contains the combined lead rows from the [genetics
  workflow](02_genetics_coloc_smr). Build it from the complete coloc and SMR exports
  with `build_leads.py`. Use the same `SMR` directory of trait-specific TSVs for
  the Figure 5C and 5D estimates and standard errors. The lead table has columns `omic_type,trait,feature,
  chrom,pos,lead_snp,pp_h4,smr_p,heidi_p`. Include missing test results.
  `directions.csv` supplies `protein,trait,lead,smr_beta` for the representative
  leads. Optional `original.csv` contains `omic_type,trait,feature,q`
  from the comparison screens. Keep the [KEGG snapshots](03_figures/enrichment)
  in this folder as well.
- `aric.csv` supplies mapped clinical results with `gene,trait,SeqId,aric,
  aric_lo,aric_hi,aric_p,aric_n,ukb_sd,aric_sd`. Use the endpoint labels
  in `assemble.py`. Supply β for continuous outcomes and log HR for events.
  Include the outcome scales used in the rank comparison. Check the
  mapped protein list whenever the hub set changes. The program checks for
  missing eligible endpoints among mapped proteins. It reselects comparisons
  from external estimates and keeps the ARIC models fixed.
- `screens` contains S1–S20, baseline kidney fits, both S39 models and
  both S40 restrictions. In the screen CSVs, Cox β denotes log HR and the CI
  is on the HR scale. S43 uses log HR throughout. The assembled tables include
  lead evidence, pairwise evidence tiers, hub rankings, 5,000 draws at a fixed
  lipid weight, the 0.33 lipid-weight comparison, and clinical replication.
  The S43 field `requires_diabetes_link` flags T2DM comparisons and comparisons
  for hubs whose two qualifying traits include T2DM.

### Sensitivity analyses

See the [ARIC comparisons](01_association_analysis/aric/COMPARISONS.md) for
kidney events, NCAN and LDL-C. To reproduce Supplementary Figure 3, supply the
Olink T2DM risk set (participant key `eid`, `time` in years, `event`, covariates
and S17 protein columns) and a second parquet table with the same `eid`,
`time`, `event` and three binary indicators. These are `drug_any` for relevant
medication exposure, `no_other` for no independent T2DM criterion and
`dm_specific` for the diabetes-specific subset. D2 reclassifies the latter
medication-only group at their existing censoring times. D3 excludes all
medication-only participants. Both start from the same original risk set.

```bash
python 01_association_analysis/medication_sensitivity.py "$RISK" "$FLAGS" "$OUT/screens/S17.csv" "$OUT/S3"
python 03_figures/figure3/medication_panels.py "$OUT/S3" "$OUT/panels"
```

Use [config/config.example.sh](config/config.example.sh) for the separate
genetic workflows. Store any local configuration outside version control.

---

## Notes on sanitization

The scripts use local path placeholders and omit participant identifiers,
application numbers and credentials. Public field codes, assay names,
variant identifiers and genomic coordinates specify the analysis inputs.

## Citation

If you use this code, please cite the associated manuscript (details to be added
on publication) and acknowledge UK Biobank. This code is released under the
[MIT License](LICENSE).
