# Colocalization, SMR and evidence tiers

Use GRCh37 coordinates throughout. Run colocalization on harmonized trait
loci with `01_run_coloc.R`. The script header lists input columns and
arguments for the source-specific significance thresholds. Retain leads
with PP.H4 > 0.8 for follow-up.

## SMR and HEIDI

From the repository root, copy `config/config.example.sh` to
`config/config.sh`. Set absolute paths to the working directories, QTL
files, SMR executable and 1000 Genomes Phase 3 European PLINK reference.
Select the omics layer and trait before sourcing the configuration.

```bash
export OMIC_TYPE=proteomics TRAIT_NAME=LDL
source config/config.sh
bash 02_genetics_coloc_smr/03_run_smr_exposure.sh INHBC
```

| Input under `WORKDIR` | Format |
|---|---|
| `pairs/TRAIT/EXPOSURE.txt` | Headerless TSV with exposure, chromosome, lead position, rsID and PP.H4 |
| `pairs/TRAIT_exposures.txt` | One exposure per line for LSF arrays |
| `rsid_maps/chrCHR_pos_to_rsid.txt` | Headerless TSV with `chr:pos` and rsID |
| `formatted_gwas/TRAIT_smr.txt` | SMR-formatted trait summary statistics. Protein BMI and CAD runs use the reference-filtered `TRAIT_smr_filtered.txt`. |

Replace `TRAIT`, `EXPOSURE` and `CHR` with the corresponding values.
Supply one tab-delimited file with a header per exposure under `EXPOSURE_DIR`.

| Layer | File suffix | Input columns (one-based) | `--peqtl-smr` |
|---|---|---|---|
| `proteomics` | `_cis_trunk.txt.gz` | 1–2 chromosome and position, 4 rsID, 5–6 other and effect alleles, 7 effect allele frequency, 11–12 beta and SE, 14 −log₁₀(P) | 5 × 10⁻⁸ |
| `metabolomics` | `_hg19.tsv` | 3–4 effect and other alleles, 5–6 beta and SE, 7 effect allele frequency, 8 P, 9–10 chromosome and position | 10⁻⁵ |

For proteins, supply cis-pQTL records within ±1 Mb of the transcription
start site (GENCODE v19). The script takes variants within ±500 kb of
each colocalization lead from those records. The probe position is the
colocalization lead for proteins and the top QTL for metabolites. Both runs
use `--smr-wind 500`, `--maf 0.01` and `--diff-freq 0.2`.

The exploratory trans-pQTL analysis ran on the server using the same
locus-based workflow with trans-pQTL inputs. It used P_HEIDI > 0.05 and
was evaluated separately from the primary cis analysis.

## Build the complete genetic lead table

Run from the repository root with Python 3.10 or later. Use the original aggregate exports for both layers. The destination directory must exist and `leads.csv` must be new.

```bash
python 02_genetics_coloc_smr/build_leads.py \
  --coloc /path/to/coloc --smr /path/to/smr --out /path/to/inputs/leads.csv
```

The coloc directory contains `pgwas_coloc_all_9traits.tsv` and `mgwas_coloc_all_9traits.tsv`. The SMR directory contains `TRAIT_pGWAS.tsv` and `TRAIT_mGWAS.tsv` for BMI, HDL, LDL, TG, SBP, DBP, eGFR, CAD and T2DM. These are the aggregate TSV exports, distinct from individual exposure files.

The builder retains successful colocalizations with PP.H4 > 0.8 outside chr6:25,500,000–34,000,000 (GRCh37, inclusive). It matches SMR by panel, trait, biomarker, chromosome and lead position and checks the lead identifier and PP.H4. Duplicate SMR records contribute at most one successful result. Conflicting successful results cause an error. Missing tests stay blank. Keep the exported P values, including numerical zeros, through Benjamini–Hochberg adjustment. The assembled tables then use 10⁻³⁰⁰ as the numeric bound for smaller P and q values, displayed as <1E-300 in S21–S38.

For S21–S38, the 46,347 SMR records include 779 MHC records and 4,844 extra non-MHC copies. The coloc exports supply 1,937 further eligible leads with no SMR record. The resulting 42,661 rows comprise 258 protein and 42,403 metabolite leads. Pass this table to `assemble.py` as `inputs/leads.csv`. Tier assignment and multiple testing are unchanged.

## Evidence tiers

Combine the screening results into `associations.csv` with columns
`omic_type,feature,trait,q`. The regression output column `fdr` is also
accepted for `q`. Use `BMI`, `CAD`, `DBP`, `HDL`, `LDL`, `SBP`, `T2DM`,
`TG`, `eGFR_Slope` and `Kidney`. Either longitudinal kidney outcome can
support the genetic trait `eGFR`. Baseline eGFR and UACR are excluded.

For a standalone tier calculation use a complete CSV per layer or an SMR directory that includes every eligible colocalization lead, including untested leads. For S21–S38 use the combined table above with `assemble.py`. A complete CSV must be supplied
with columns `feature,trait,chrom,pos,lead_snp,pp_h4,smr_p,heidi_p`.
Include eligible colocalization leads without SMR results and leave missing
test values blank. Include every trait's full set of tests before adjustment.

```bash
python 02_genetics_coloc_smr/build_tier_list.py \
  --associations /path/to/data/associations.csv \
  --proteins /path/to/data/smr/proteomics/results \
  --metabolites /path/to/data/smr/metabolomics/results \
  --out /path/to/data/ukb_analysis/comprehensive_summary
```

The script excludes the extended MHC (chr6, 25.5–34.0 Mb) and counts each
biomarker–trait–lead position once.

| Manuscript tier | Evidence required |
|---|---|
| 3 | PP.H4 > 0.8 |
| 2 | Tier 3 and clinical q < 0.05 |
| 1 | Tier 2 and both SMR and HEIDI criteria met at the same lead |

Cis proteins require P_SMR < 0.05 and P_HEIDI > 0.01. Repeat with
`--protein-heidi 0.05` in a separate output directory for the sensitivity
analysis. Metabolites require SMR q < 0.05 across available metabolite–lead
tests within each trait and P_HEIDI > 0.05.

`lead_evidence.csv` retains the locus results. `evidence_tiers.csv` reports
the strongest tier for each pair, choosing the lowest SMR P within that
tier and breaking ties by the highest PP.H4. `tier3_heidi_pass.csv` contains
the manuscript Tier 1 subset used by the figure scripts.
