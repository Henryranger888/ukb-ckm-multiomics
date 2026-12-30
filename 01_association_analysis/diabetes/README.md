# UK Biobank incident type 2 diabetes

## Supplied analysis files

The [panel driver](../run_panel.py) fits S17 and S18 on the supplied risk sets. The [table assembly](../../02_genetics_coloc_smr/assemble.py) uses those estimates and the T2DM genetic leads. Both steps preserve the supplied eligibility, events and follow-up. Neither step calls the reconstruction below.

The supplied risk sets use a row-position join for field 130708. The row order differs between the ID and date exports. Treat these estimates as provisional pending reconciliation by participant ID.

## Establish the participant keys

Use a study-authorized export that places the participant identifier (`eid`) and first E11 occurrence date (field 130708) together in the same record from the study release. Retain participants without a date. Include the E11 source code (field 130709) when available. Verify the export's provenance before running the analysis. A previous table created by joining row numbers, a sort across independent partitions, or matching aggregate frequencies cannot establish participant identity.

Supply these pandas data frames. Use digit strings or integers for identifiers and ISO calendar dates or datetime values for dates.

- `roster` contains one row per participant from the full recruitment population, before any diabetes exclusions. Include `eid`, `baseline_date` and `visit_date_i1` (field 53, visits 0 and 1), `death_date`, `hba1c_i0` and `hba1c_i1` (30750, mmol/mol), `dm_doctor_i0` (2443), and `med6177_i0` and `med6153_i0` (arrays of integer codes or null).
- `first_occurrence` contains `eid`, `p130708` and preferably `p130709`. The module checks that the IDs are unique and cover the entire roster.
- `reference` is the original release's unlinked `p130708` and preferably `p130709` columns. The module compares the frequencies of all dates including nulls, and of date/source pairs when both inputs supply the source. The reference is used only for that check.
- `hospital` contains `eid`, `epistart` and `diag_icd10`. Join inpatient diagnoses to episodes on **both** `eid` and `ins_index`. Use all diagnosis positions. `gp` contains `eid`, `event_dt` and `read_3`. For large inputs, select only the qualifying codes at source. Alternatively supply verified per-participant minima as `clinical` with columns `eid`, `diabetes_date`, `t2dm_date`.
- `covariates` contains `eid`, `sex`, `age_at_baseline`, `pc1` through `pc10` and, for Olink only, `smoking_status` (field 20116, visit 0). Use the complete baseline roster.
- `processed_markers` contains `eid` and the marker columns specified by the list `features`. Start from the complete assay population and apply the study's panel processing and quality controls to the rebuilt cohort. Previous T2DM-specific input matrices can omit newly eligible participants.

## Rebuild the cohort

The clinical window is 1950-01-01 through 2025-12-31, inclusive. Hospital ICD-10 prefixes E08, E09, E10, E11 and E13 provide the baseline clinical exclusion. The incident list omits E10. The two primary-care Read v3 lists in `read3_codes.json` are applied separately.

Exclude participants with a qualifying diabetes code or first E11 date on or before recruitment, baseline HbA1c of at least 48 mmol/mol, a doctor diagnosis response of 1, or treatment code 3 in either medication array.

Take the earliest qualifying post-recruitment clinical or first E11 date or the repeat visit with HbA1c of at least 48 mmol/mol. The original timing rule gives an event priority. In the absence of an event, use death if recorded, otherwise 2023-12-31. Divide elapsed days by 365.25 and require positive follow-up. Review the returned aggregate counts, particularly events after death and exact E11 matches to clinical dates, before fitting models. The function preserves the original timing rule even if it flags a discrepancy.

## Run each panel separately

Place the diabetes folder and its parent association folder on the Python import path. The cohort and marker data remain in the approved analysis environment.

```python
from ukb_t2dm import clinical_dates, derive, panel_data, check_for_reporting
from cox_regression import run

clinical = clinical_dates(hospital, gp)
cohort, audit = derive(roster, first_occurrence, reference, clinical)
print(audit)
# Set this Boolean from the documented export provenance.
check_for_reporting(audit, direct_key_confirmed=direct_key_confirmed)

# After reviewing the linkage and event audit, use "olink" or "nmr".
frame, controls = panel_data(cohort, covariates, processed_markers, features, panel)
results = run(frame, features, "follow_up_years", "event", controls, penalizer=0.0)
```

Both panels adjust for sex, age and ten genetic principal components. Olink uses former, current and declined (−3) indicators with never as reference and excludes missing smoking. NMR uses no smoking term or smoking-based exclusion. Fit each full panel for its own Benjamini–Hochberg correction.

## Synthetic checks

From this folder run `python -B -m unittest -v test_ukb_t2dm` with NumPy and pandas installed. The tests cover key and release checks, order invariance, baseline exclusions, event and censor selection, and panel-specific smoking handling. They cannot verify the provenance of a participant export.
