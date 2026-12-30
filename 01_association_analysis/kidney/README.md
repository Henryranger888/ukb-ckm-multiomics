# UK Biobank kidney outcomes

Run `python ukb_kidney.py roster.csv primary_care.csv records.csv /path/to/output`
with ISO dates, a consistent local key and blank missing values. Keep records
outside the repository. Use a QC roster per panel and apply the [model-specific
covariates](../README.md) after deriving outcomes.

## Inputs

- `roster.csv` has one row per `id`. Supply `baseline_date,age,female,cr,cy,alt`
  and `repeat_date,repeat_age,repeat_cr,repeat_cy,repeat_alt` from recruitment
  and the first repeat visit. Use fields 53, 21003, 30700 (µmol/L), 30720
  (mg/L) and 23478 multiplied by 1,000 for `alt`. Code female as 1 and male as 0.
- Supply **recruitment-only** `uacr_mg_g_i0` in mg/g. The helper `baseline_uacr`
  uses fields 30500, 30505 and 30510 at instance 0, substitutes 6.7 where
  flagged below detection, divides by urine creatinine × 0.000113 and
  rounds to two decimals. Exclude missing recruitment UACR even if a repeat exists.
- Include `death_date,loss_date,contact_date`. For contact use the earliest
  post-recruitment primary care date through 2017, hospital episode start
  (admission if missing) or visit date at instances 1–3. Death, an eligible
  laboratory value or a qualifying event code can also establish follow-up.
- `primary_care.csv` has `id,date,read_2,read_3,value1,value2` with date from
  `event_dt`. Both endpoints and panels use Read v2 `44J3.` or Read v3
  `XE2q5`, `44J3.`, `.44J3` in 1990–2017. Use the first numeric value,
  retain 10–1,500 µmol/L and take daily medians. Prepared medians in
  `id,date,cr` are also accepted.
- `records.csv` has `id,date,code`, including pre-recruitment history.
  Pair hospital fields 41270 and 41280 by array position for N18.0, N18.5
  and Z94.0. Add Z99.2 and T86.1 from linked inpatient diagnoses using
  episode start, joining participant and episode keys. Include Read v3 codes
  on GP event dates and OMOP procedure concept IDs on procedure dates.
  `clinical_codes` defines the exact lists used for exclusions and events.
  Access alone, education and unrelated procedures are excluded. A single
  treatment code qualifies and does not establish maintenance dialysis.

## Outputs

- `egfr_slope.csv` uses baseline field 30700 and the latest repeat 30700 or
  GP measurement ≥3 calendar years later through death, loss or 31 December
  2025. Use the 2021 CKD-EPI combined equation at both ends only when
  both markers are available at both visits, otherwise creatinine at both.
  Annualize using 365.25 days per year. A visit wins a same-day tie.
- `kidney_event.csv` uses the first qualifying code or ≥40% decline in
  creatinine-based eGFR. Use 30700 then 23478 at each visit. A missing
  baseline may use the nearest GP result from two months before through
  one month after enrollment, earlier on ties. Assess events after the
  later of recruitment and that draw. Exclude prior codes through recruitment,
  baseline eGFR <15, absent follow-up and events or censoring by day 30.
  Time begins on day 30 and ends at the event or earliest of death, loss,
  31 May 2022 and ten calendar years after recruitment. Use combined eGFR
  for baseline adjustment if available from visit measures. An isolated
  follow-up eGFR <15 is insufficient. The S40 restriction `without_ckd`
  requires baseline eGFR ≥60 and UACR <30 mg/g.

To reproduce longitudinal marker preprocessing, call `build(..., pre_filter=True)`
for the event roster before eGFR and landmark restrictions. Use the slope
roster separately. Median-fill missing Olink values within each roster and
NMR values in the QC panel before subsetting. Clip each roster's markers
to the median ±5 median absolute deviations (IQR/1.349 if zero, skip
clipping if both are zero) before requiring complete PCs and applying the
remaining model restrictions. S40 uses the same processed markers as the
primary event screen. Join on `id` and restandardize in each analysis set.
