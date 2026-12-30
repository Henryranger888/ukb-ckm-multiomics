## Section 3.7 sensitivity comparisons

Run from `01_association_analysis` with the standard analysis dependencies.
Use approved local data and output directories outside the checkout.
The first command uses the existing UKB results and S5 input. Include a
participant-aligned `statin` indicator from `sensitivity.statin_flag`
using all UKB field 20003 recruitment arrays. Preserve missing linkage.

```sh
python sensitivity.py "$SCREENS" "$OUT" --ldl "$S5_WITH_STATIN" \
  --features angptl3 ctsb il1rn inhbb inhbc ncan
python aric/comparisons.py "$VISIT5" "$VISITS" "$HOSPITAL" "$PAIRS" \
  "$OUT/LDL_selected.csv" "$OUT"
```

Use the [ARIC input schemas](README.md) for the four ARIC validation inputs.
Supply Visit 5 before kidney endpoint derivation with a unique local `key`.
Use `CHOLMDCODE53` for `lipid_treatment` and measured LDL-C in mg/dL.
The pairs file can contain the full S43 list. Only kidney events and LDL-C
are selected here. No PCs are needed. Smoking is categorical with never as
reference. All outputs are aggregate estimates or counts.

- `kidney_estimates.csv` gives both 40% decline definitions for the kidney
  pairs. `b` and its limits are log HR, while `hr`, `low` and `high`
  are exponentiated. `kidney_overlap.csv` compares event status and event
  times among NCAN participants present under both definitions.
- `NCAN_interactions.csv` uses one NCAN SD from the full event cohort before
  selecting Black and White participants. The unpenalized Cox model includes
  NCAN, race, their interaction, age, sex, smoking, UACR and baseline eGFR,
  with separate baseline hazards by center. The ratio compares Black to
  White participants. The second fit retains centers with both groups.
- `LDL_comparisons.csv` joins UKB estimates to ARIC estimates for full cohorts
  and recorded nonusers. Both cohorts retain each protein's full-analysis
  scale and fit the LDL-C ridge model separately within each subset.
  Untreated analyses use measured LDL-C in mmol/L. UKB `untreated` uses
  reported nonuse, and `untreated_no_statin` also excludes medication-coded
  statin use. Both use ARIC inventory nonusers for comparison. The UKB effect
  and P value are `beta` and `p`. ARIC fields have the `ARIC_` prefix.
