# ARIC external validation

Run `validate.py` on a harmonized Visit 5 analysis table and the UK Biobank
comparison set for Supplementary Table S43. Source extraction, consent filtering,
record linkage and diabetes ascertainment take place before this step.

```bash
python validate.py visit5.csv ukb_pairs.csv aric_estimates.csv
```

## Inputs

- `ukb_pairs.csv` contains one row per association with columns `protein`,
  `trait` and `ukb_effect`. Use gene symbols and the trait codes below. Supply
  the standardized UKB linear coefficient or unpenalized log hazard ratio.
  S43 includes 19 nonrenal Tier 1 pairs and 12 longitudinal kidney pairs (8 events and 4 slopes)
  with UKB q < 0.05.
- `visit5.csv` contains one row per participant with the log2 ANML SomaScan
  sample measurements passing QC. Use the `SeqId_` columns in `ASSAYS`.
  Include `age`, `male` (0/1), `CIGT52` or harmonized `smoking`,
  `race` and `center` (reference levels W and F). Include `PC1` through
  `PC10` for the matched-subset comparisons. Leave missing values blank.

| Trait | Additional columns | Outcome |
|---|---|---|
| `ldl` | `ldl_mg_dl`, `lipid_treatment` (0/1) | LDL-C in mmol/L, divided by 0.7 if treated |
| `hdl`, `tg` | `hdl_mg_dl`, `tg_mg_dl` | Standardized HDL-C or triglycerides |
| `dbp` | `dbp_mm_hg`, `bp_treatment` (0/1) | Diastolic pressure plus 10 mmHg if treated |
| `dm` | `dm_time`, `dm_event` | Incident diabetes in the baseline diabetes-free risk set |
| `slope` | `uacr`, `slope` | Annual eGFR change |
| `kidney` | `uacr`, `baseline_egfr`, `kidney_eligible`, `kidney_time`, `kidney_event` | Composite kidney event |

Use follow-up in years and 0/1 events. Leave both fields blank outside each
risk set. For `kidney_eligible`, mark baseline eligibility before the 30-day
exclusion so the protein capping reference includes all eligible participants.

## Optional kidney endpoint derivation

To derive the kidney columns from longitudinal measurements and hospital
records, retain baseline `uacr`, omit the derived kidney columns and run

```bash
python validate.py visit5.csv ukb_pairs.csv aric_estimates.csv \
  --visits egfr.csv --hospital codes.csv
```

For a ≥40% eGFR decline, compare visit 5 with visits 6 and 7 separately.
The default uses creatinine-based eGFR at both visits. With
`--kidney-rule paired_if_available`, use combined creatinine–cystatin C eGFR
when available at both visits and creatinine-based eGFR at both otherwise.
A follow-up eGFR below 15 alone does not qualify as an event.

Use a common local linkage column `key` across the three ARIC files and express
all days relative to one origin. Provide the following inputs.

- Visit 5 table — `draw_day`, `hospital_end_day` (surveillance cutoff),
  `event_death_day` and `slope_death_day` (earliest recorded death in the
  applicable sources, blank if none).
- eGFR — one row per `key` and `visit`, with collection `day`, combined
  creatinine–cystatin C `egfr_cc` and creatinine-only `egfr_cr`. Supply visits
  through visit 7, including earlier visits for exclusion of kidney failure.
- Hospital — one `key`, `day`, `code` row per diagnosis or procedure.
  Preserve ICD punctuation and leading zeros. Include pre-baseline records.

## Models and comparison

The Visit 5 reader maps `CIGT52` 1 (current), 2 (former) and 3 (never) to
`smoking` 2, 1 and 0 respectively. Leave unknown (4) and missing responses
blank in `smoking`. If both columns are supplied the values must agree.
Exclude unknown and missing status. All traits and PC comparisons
use separate current and former indicators with never as reference.
To reproduce the earlier S43 estimates, use `--archived-smoking`. This
retains categorical smoking for HDL-C and triglycerides and uses a single
numeric term for the other traits.

Protein values are capped at the median ±5 median absolute deviations and
standardized. HDL-C and triglycerides use OLS with standardized outcomes.
For the log-TG sensitivity, use the natural logarithm of positive
`tg_mg_dl` values before standardization and pair these results with
UKB log-TG estimates for the same proteins. Check the input range and
confirm the same participants qualify for each model.
LDL-C, diastolic pressure and slope use linear ridge regression (0.01).
Cox models are unpenalized by default, as in Table S43. To fit ridge-penalized
Cox models, pass `--cox-penalty 0.01` and supply matching UKB estimates.
Kidney models include raw UACR, with baseline eGFR added for events.

The primary model uses race and field center indicators, with White and
center F as reference groups. The two subset models use
identical participants with complete PCs and either race and field center
or the first ten PCs. Results include model-scale coefficients and 95% CIs
(log HR for events). Replication requires matching directions and a two-sided
ARIC P < 0.05. Spearman correlation uses the full sample's standardized linear
coefficients and log hazard ratios.

See [Section 3.7 comparisons](COMPARISONS.md) for the two kidney definitions, the exploratory NCAN interaction and off-treatment LDL-C estimates.
