# UK Biobank Kidney Multi-Omics Analysis

Analysis code for a UK Biobank (UKB) study linking the **plasma proteome (Olink)**
and **NMR metabolome** to **kidney function** — cross-sectional eGFR and
longitudinal eGFR decline (eGFR slope) — and following the leading candidates
through to **genetic causal inference** (colocalization and SMR/HEIDI) across a
panel of cardiometabolic traits.

```
association ──► genetics (coloc / SMR) ──► figures + tables
 (linear/Cox)     (candidate tiering, hubs)   (R / Python)
```

> **Data availability.** This repository contains **code only**. No
> individual-level UK Biobank data, derived phenotypes, or results are included.
> UKB data are available to approved researchers under a Material Transfer
> Agreement via the [UK Biobank Access Management System](https://www.ukbiobank.ac.uk/).
> All hard-coded file paths have been replaced with the placeholder
> `/path/to/data` — set this to your own local data root before running.
> Participant identifiers and project-specific basket/application identifiers
> have been removed.

---

## Repository layout

| Stage | Directory | What it does |
|------|-----------|--------------|
| 1 | [`01_association_analysis/`](01_association_analysis) | Linear (continuous) and Cox (time-to-event) omics–trait association — Python |
| 2 | [`02_genetics_coloc_smr/`](02_genetics_coloc_smr) | Colocalization, SMR/HEIDI overlap, candidate tiering, hub scoring — R / Python |
| 3 | [`03_figures/`](03_figures) | Manuscript figures — R / Python |
| 4 | [`04_tables/`](04_tables) | Baseline characteristics and supplementary tables — Python |

### 1 · Association analysis (Python)

Each omics feature (protein or metabolite) is tested against an outcome,
adjusted for a fixed covariate set, with Benjamini–Hochberg FDR across features.
Two representative templates are provided; the covariates are written as symbols
(`C1..Ck`) — substitute your study's covariates (e.g. age, sex, genetic PCs,
clinical factors).

- `linear_regression.py` — OLS for a continuous outcome: `outcome ~ feature + covariates` (per-SD beta)
- `cox_regression.py` — Cox proportional-hazards for time-to-event: `Surv(time, event) ~ feature + covariates` (per-SD HR, `lifelines`)

### 2 · Genetics: colocalization, SMR/HEIDI, tiering, hubs (R / Python)

Follows association hits into causal genetics by integrating pQTL/mQTL with trait GWAS.

- `01_run_coloc.R` — Bayesian colocalization (`coloc.abf`) of one exposure
  (pQTL/mQTL) against every locus "trunk" file of an outcome trait, with chr:pos
  matching and allele harmonization (exact / flipped with beta+EAF correction /
  excluded); loci lacking overlap or a genome-wide-significant SNP in both
  datasets are skipped and logged
- `03_run_smr_exposure.sh` — SMR + HEIDI for each coloc-positive locus (LSF job
  array or standalone); builds a per-exposure `.esd`/BESD in a cis window and
  runs the `smr` toolkit against the reference panel and trait GWAS
- `analyze_smr_heidi_overlap.R` — overlap of SMR/HEIDI signals with association results (FDR)
- `analyze_cross_trait.R` — cross-trait SMR sharing
- `build_tier_list.py` — tier candidates by evidence strength
- `build_hub_scores.py` — multi-trait "hub" scoring of prioritized proteins

### 3 · Figures (R / Python)

Volcano, Miami/Manhattan, forest, UpSet, Venn, protein–metabolite correlation,
hub lollipops/networks, genome ideograms/phenograms, and LocusZoom-style
regional plots. File names map to manuscript figure panels (e.g. `figure5A_*`,
`figure5B_*`, `figure5C_forest.R`, `figure7_phenogram.R`).

### 4 · Tables (Python)

- `create_baseline_table.py` — Table 1 baseline characteristics
- `create_table2_kidney_genetics.py` — kidney genetics table
- `create_supplementary_tables.py`, `create_supplementary_smr_coloc.py` — supplementary tables (`openpyxl`)

---

## Requirements

- **Python 3.14** — see [`requirements.txt`](requirements.txt)
  (pandas, numpy, scipy, statsmodels, lifelines, matplotlib, matplotlib-venn, upsetplot, openpyxl)
- **R ≥ 4.3** — tidyverse, data.table, coloc, ComplexHeatmap, circlize, igraph,
  UpSetR, VennDiagram, corrplot, cowplot, patchwork, ggrepel, ggtext, ragg
- External tools assumed on `PATH` for the genetics stage: PLINK and the
  [SMR](https://yanglab.westlake.edu.cn/software/smr/) toolkit (for the SMR/HEIDI
  inputs consumed here)

### Setup

```bash
# Conda (Python + R together)
conda env create -f environment.yml
conda activate ukb-kidney-multiomics

# or Python only
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```

Inside R, install `coloc` (not on conda):

```r
install.packages("coloc")
```

---

## Running

1. Point the placeholder `/path/to/data` at your local UKB data root (an
   environment variable or a top-of-file edit, depending on the script).
2. Run the stages in numeric order (`01_…` → `04_…`). Scripts are self-contained
   and documented in their headers.

The scripts expect a directory of intermediate CSV/Parquet exports (phenotypes,
proteomics, metabolomics). Because no data ships with this repository, you will
need UKB access and your own phenotype/omics tables before these scripts can run.

---

## Notes on sanitization

To make this repository publishable, project-specific details were removed while
keeping the code scientifically faithful:

- Absolute machine paths replaced with `/path/to/data`.
- No participant identifiers, cohort counts, application/basket IDs, or
  credentials are present.
- Public identifiers essential to reproducibility are **retained**: UKB field
  IDs, OMOP concept IDs, ICD-10 / Read codes, rsIDs, gene symbols and genomic
  coordinates.

## Citation

If you use this code, please cite the associated manuscript (details to be added
on publication) and acknowledge UK Biobank. This code is released under the
[MIT License](LICENSE).
