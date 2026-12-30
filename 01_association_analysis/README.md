# UK Biobank clinical models

Run from this directory. Keep all data and analysis outputs outside the repository.
The input is an approved, QC-processed biomarker matrix joined one-to-one to
clinical records by participant key. Start each trait with the eligible assay
roster. Reusing a BMI roster or a roster prefiltered on smoking changes some
denominators.

## Cohorts and covariates

Use numeric `sex` (0 female, 1 male), `age_at_baseline` and `pc1` through
`pc10` in both panels. Olink additionally uses `smoking_status` (UKB
20116, instance 0). Never (0) is the reference. Former (1), current (2)
and prefer not to answer (−3) each have a separate indicator. Drop blanks.
**NMR has no smoking adjustment or smoking eligibility requirement.**
Remove incomplete required clinical fields, then use feature-specific
complete cases for linear fits. Supply complete preprocessed Cox markers.

| Tables, Olink then NMR | Trait | Required fields and handling |
|---|---|---|
| S1–S4, S7–S8 | `bmi`, `hdl`, `tg` | Measured `bmi_baseline`, `hdl_baseline`, `tg_baseline`. Use unlogged TG. The Olink protein `tg` is a separate feature. |
| S5–S6 | `ldl` | `ldl_baseline` in mmol/L, divided by 0.7 if `baseline_lipid_lowering_drug` is 1. |
| S9–S12 | `sbp`, `dbp` | `sbp_baseline` and `dbp_baseline` in mmHg, plus 15 and 10 respectively if `baseline_bp_lowering_drug` is 1. |
| Baseline kidney | `egfr`, `uacr` | Use `baseline_egfr` and recruitment `uacr_mg_g_i0` (mg/g). Each is a covariate for the other. |
| S13–S14 | `slope` | Annual eGFR change in `slope`, adjusted for `uacr_mg_g_i0`. |
| S15–S18 | `cad`, `t2dm` | Incident disease risk sets with positive integer `days` and 0/1 `event`. |
| S19–S20 | `kidney_event` | Positive `days` after the landmark, `event`, `baseline_egfr` and `uacr_mg_g_i0`. Adjust for both renal measures. |
| S39 | `cad_egfr_subset`, `cad_egfr` | The same Olink CAD participants with baseline eGFR, first without and then with eGFR adjustment. |
| S40 | `kidney_no_ckd` | Restrict the kidney event model to eGFR ≥60 and UACR <30 mg/g. S40p is Olink and S40m is the NMR counterpart. |

Use 0 for no treatment and 1 for treatment. Supply measured outcomes before
treatment adjustments. See [kidney](kidney/README.md) for kidney inputs.

## Input names

Use one Parquet file per screen (S1.parquet to S20.parquet), plus
`baseline_olink.parquet` and `baseline_nmr.parquet` for both baseline
kidney outcomes. Supply a unique participant key and one column per
marker, with the names in `olink_features.txt` and `nmr_features.txt`,
one per line in analysis order. Include baseline eGFR in S15 for S39.
S40 uses S19 and S20. S17 and S18 use the supplied T2DM risk sets and
retain the original event and follow-up dates. To convert unrounded years
to days, multiply by 365.25 and round to the nearest integer. The historical
E11 linkage remains provisional. The [diabetes workflow](diabetes) describes
the separate reconstruction from directly keyed records.

For the continuous nonrenal and incident disease screens use the prepared
QC panels. Remove missing required clinical fields within each trait.
Do not trim the NMR sample at ±3 SD. Median-fill missing primary NMR
marker values on the QC panel before selecting the trait sample. Use
observed finite markers for the two cross-sectional kidney phenotypes,
so N can vary between assays. The [kidney guide](kidney) describes
imputation and clipping for longitudinal kidney outcomes separately.

For the known-status smoking sensitivity, restrict each prepared Olink
input to 0, 1 and 2 in field 20116 before fitting. The model omits the
declined indicator when no one declined. Leave NMR inputs unchanged.
For the triglyceride sensitivity, replace positive `tg_baseline` values
with their natural logarithms in a copy of each TG input. Check for
nonpositive values first. Preserve the assay columns and participant set.
Run S7 and S8 on these copies and calculate q values within each panel.

## CAD

```sh
python cad.py roster.csv episodes.csv diagnoses.csv cad_outcomes.csv
```

Supply ISO dates and consistent keys. The assay roster has `id,baseline_date,death_date,loss_date`
(recruitment field 53 instance 0, first death date and loss field 191).
Hospital episodes have `id,ins_index,epistart,admidate` and linked diagnosis
rows have `id,ins_index,diag_icd10`. The code uses all diagnosis positions
for I20–I25, pairing on both keys, and fills absent episode starts with
admission dates. Resolve any remaining missing or invalid CAD dates before
analysis. Exclude CAD on or before recruitment. Count the first subsequent
CAD through the earliest of death, loss and 31 May 2022, inclusive. Retain
participants without any hospital record and require positive follow-up.
Join the output by `id`. For S39 include recruitment `cr,cy,age,female` as
defined in the kidney roster. CAD uses the combined CKD-EPI equation when
both measurements exist and creatinine alone otherwise.

## Fitting

```sh
python ukb_models.py --input panel.csv --panel olink --trait cad --features pcsk9 fn1 nudt5 --output example.csv
python run_panel.py /path/to/prepared /path/to/results S15 S39base S39egfr
python -B -m unittest discover -s tests
```

The first example is a subset check. For study-wide q values include **all**
features in that trait and panel. The second command uses `S15.parquet` and
`olink_features.txt` (one feature name per line). See `run_panel.SCREENS`
for the other input names. The fast path requires PyArrow for Parquet and
a C++17 compiler for Cox fits. The reference solvers use NumPy and lifelines.
The screen reports two-sided P values and Benjamini–Hochberg q values.

Linear models use ridge regression with 0.01 added to every diagonal entry,
including the intercept. Olink BMI, HDL-C and TG standardize the outcome,
protein, age and PCs by sample SD. The other linear fits retain outcome
units and scale markers by population SD. All use t tests. The six
nonrenal Olink continuous traits use 1.96 × SE intervals and remaining
linear fits use t intervals. Cox fits are unpenalized (`--penalizer 0`)
with Efron ties, HRs per sample SD and Wald confidence intervals.

`sensitivity.py RESULTS DEST` compares the paired S39 screens and S19/S20
against S40p/S40m. For selected LDL-C checks add `--ldl S5.parquet --features`
and the protein names. These retain the full LDL-C cohort's protein SD, report
nominal P values and restrict to reported nonusers. To check medication codes
as well, include a participant-aligned `statin` flag from `statin_flag` using
all UKB 20003 instance-0 columns. Leave unlinked flags missing. These
restrictions describe recorded medication use.
