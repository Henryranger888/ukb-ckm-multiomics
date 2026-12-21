# UK Biobank kidney outcomes

Use one QC roster per layer, a local linkage key `id`, ISO dates and blank
cells for missing values. Store participant-level files outside the repository.

```bash
python ukb_kidney.py roster.csv primary_care.csv records.csv /path/to/output
```

## Inputs

| File | Columns | Preparation |
|---|---|---|
| `roster.csv` | `id,baseline_date,age,female,cr,cy,alt,uacr` | One row per participant. Female = 1, male = 0. Supply UACR in mg/g. |
| Same roster | `repeat_date,repeat_age,repeat_cr,repeat_cy,repeat_alt` | First repeat assessment (instance 1). |
| Same roster | `death_date,loss_date,contact_date` | First post-baseline contact across primary care through 2017, hospital episodes and repeat assessments. |
| `primary_care.csv` | `id,date,slope_cr,event_cr` | One row per day with either creatinine series available. |
| `records.csv` | `id,date,code` | Hospital, primary care and procedure records including pre-baseline history. |

Use UKB fields 53 (visit date), 21003 (age), 30700 (creatinine, µmol/L)
and 30720 (cystatin C, mg/L). For `alt`, convert field 23478 to µmol/L
by multiplying by 1,000. Use baseline UACR with the repeat value as fallback
for the combined UACR covariate.

### Primary care creatinine

Use numeric values from 10 to 1,500 µmol/L and take daily medians.
Read records cover 1990–2017. Take the first available numeric value of
`value1` and `value2`.

- `slope_cr` uses Read v3 `XE2q5` or Read v2 `44J3.`
- `event_cr` uses Read v3 descriptions matching `[Ss]erum [Cc]reatinine$`
  and OMOP concept 37392176 with µmol/L units or a matching Read result
  (including Read v2 `44J3.`). Deduplicate identical participant, date and
  value combinations before computing the median.

### Kidney codes

Use the earliest hospital date for each ICD-10 code (fields 41270 and 41280)
and exact primary care mappings to N18.5, N18.0 and Z94.0. Use UKB resource
592 for Read v3 mappings and descriptions. Label Read v3 records matching
`[Dd]ialysis` as `dialysis`. Supply linked OMOP procedure concept IDs as
codes. The list in `ukb_kidney.py` includes dialysis and access procedures.

## Outputs

- `egfr_slope.csv` (S13–S14) uses the last measurement at least three
  years after baseline, through death or loss to follow-up. The combined
  2021 CKD-EPI equation requires both markers at both assessments. Otherwise
  both estimates use creatinine alone. Annual change uses 365.25 days per year.
- `kidney_event.csv` (S19–S20) uses the first qualifying code or a ≥40%
  decline in creatinine-based eGFR. Baseline creatinine uses the study assay,
  then the alternative assay, then the closest primary care value from two
  months before to one month after baseline. Follow-up excludes prior kidney
  codes, baseline eGFR below 15, absent follow-up and events or censoring by
  day 30. Time runs from day 30 to the event or the earliest of death, loss
  to follow-up, 31 May 2022 and 10 years after baseline.
- For S40, restrict to `without_ckd` (baseline eGFR ≥60 and UACR <30).
  Join the relevant biomarker matrix and covariates by `id` before fitting
  each model. Include UACR for both outcomes and baseline eGFR for events.
