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

Run each UKB model on one endpoint and omics layer at a time. Supply a
prepared analysis table with the outcome, numeric covariates and biomarkers.
Use `--covariates` and `--features` to specify columns. Each script applies
Benjamini–Hochberg correction across features. The UKB models include age,
sex and PC1–PC10, with smoking except in the baseline eGFR and UACR
metabolite models. Apply the treatment adjustments to LDL-C and blood
pressure before fitting the models.

- [`kidney/`](01_association_analysis/kidney) derives eGFR slope, the composite
  kidney event and the subgroup without baseline CKD.
- `linear_regression.py` uses ridge regression (0.01 added to the diagonal
  of X′X). For proteomic BMI, HDL-C and triglycerides, use
  `--model standardized-ridge` to standardize the protein, outcome, age and
  genetic PCs by their sample SDs. Supply sex and two smoking indicators
  as binary variables. Use `--normal-ci` for the 1.96 × SE intervals in the
  six nonrenal protein tables.
- `cox_regression.py` fits the screening model with `penalizer=0.01` and
  an unpenalized model on the same participants. Columns ending in `_unpen`
  contain the refit estimates, confidence limits, P values and FDR.
  Use `--no-unpenalized` for screening alone or `--penalizer 0` for refits alone.
- [`aric/`](01_association_analysis/aric) fits the Visit 5 validation models
  and the matched genetic PC comparisons for Supplementary Table S43.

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

The table maps the plotting scripts to the manuscript panels.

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

Figures 5A and 5B share [`hub_scores.R`](03_figures/figure5/hub_scores.R).
Both read `comprehensive_summary/tier3_heidi_pass.csv` under the data root,
with one representative lead per protein–trait pair. The input flag `tier3`
denotes manuscript Tier 1. Both panels include proteins linked to at least two traits.

The score is `2 × DD + 2 × TD + SS + 0.2 × EE`. DD counts CKM domains
and TD counts trait categories (kidney, blood pressure/CAD, lipids,
glycemia/adiposity). For each category, sum −log₁₀(P_SMR) across links
and take ln(1 + sum). SS adds these terms with weight 0.25 for lipids
and 1 otherwise. EE counts links up to two in the metabolic domain and
one in each other domain.

Run `5b/figure_5.R` before `5b/weight_perturbation.py`. The latter varies
the four component weights independently over 5,000 uniform draws on [0, 1],
keeping the lipid weight, log transform and edge caps fixed. All three scripts
accept the data root as their first argument.

Figure 6B reads `comprehensive_summary/lead_evidence.csv` from the tier builder.
Run `Rscript 03_figures/figure6/figure_6.R /path/to/data/ukb_analysis` to
write the heatmap to `forest_plots/`.

---

## Requirements

- **Python 3.14** — see [`requirements.txt`](requirements.txt)
  (pandas, numpy, scipy, statsmodels, lifelines, matplotlib, requests)
- **R ≥ 4.3** — tidyverse, data.table, coloc, cowplot, patchwork, ggrepel, ggnewscale and moloc for S41
- PLINK reference files and the [SMR](https://yanglab.westlake.edu.cn/software/smr/) executable for genetic follow-up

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

## Running

1. Prepare the study-specific inputs and set the local paths in place of
   `/path/to/data`. Run each model with `--help` to see its arguments.
2. Copy [`config/config.example.sh`](config/config.example.sh) to
   `config/config.sh` and edit the paths before sourcing it.
3. Run the [genetics workflow](02_genetics_coloc_smr), saving tier outputs
   under `comprehensive_summary/`. Keep the Figure 5 scripts together so
   both panels can load the shared scoring function.

---

## Notes on sanitization

The scripts use local path placeholders and omit participant identifiers,
application numbers and credentials. Public field codes, assay names,
variant identifiers and genomic coordinates specify the analysis inputs.

## Citation

If you use this code, please cite the associated manuscript (details to be added
on publication) and acknowledge UK Biobank. This code is released under the
[MIT License](LICENSE).
