"""Rebuild UK Biobank T2DM eligibility and follow-up using explicit participant keys.

All functions operate in memory. No row-level output is written. See README.md
for input provenance, source columns and the original event-date policy.
"""
from pathlib import Path
import json

import numpy as np
import pandas as pd

PC = [f"pc{i}" for i in range(1, 11)]
SMOKING = ["former", "current", "declined"]
FIRST = ["p130708", "p130709"]
PANEL = ["sex", "age_at_baseline"]
READ3 = json.loads(Path(__file__).with_name("read3_codes.json").read_text())


def _keyed(df, columns, label):
    required = ["eid", *columns]
    if not df.columns.is_unique or not set(required).issubset(df.columns):
        raise ValueError(f"Missing or duplicate columns in {label}")
    result = df[required].copy()
    ids = result.eid.astype("string")
    if not ids.str.fullmatch(r"[0-9]+", na=False).all() or ids.duplicated().any():
        raise ValueError(f"Missing, invalid or duplicate eid in {label}")
    result["eid"] = ids
    return result.set_index("eid", verify_integrity=True)


def _day(series):
    if pd.api.types.is_numeric_dtype(series) and series.notna().any():
        raise ValueError("Calendar dates must be ISO dates or datetime values")
    d = pd.to_datetime(series, errors="raise")
    if d.dt.tz is not None or d.ne(d.dt.normalize()).where(d.notna(), False).any():
        raise ValueError("Dates must be local calendar dates")
    return d.astype("datetime64[ns]")


def _release_profile(df, fields):
    pair = df[fields].copy()
    pair["p130708"] = _day(pair.p130708)
    if "p130709" in fields:
        pair["p130709"] = pd.to_numeric(pair.p130709, errors="raise").astype("Int64")
        if not pair.p130708.isna().equals(pair.p130709.isna()):
            raise ValueError("Field 130708 and 130709 missingness differs")
    return pair


def checked_first_occurrence(roster, keyed, reference):
    """Require direct-key fields and a complete roster with the same release profile.

    The reference needs only the unlinked date and optional source. No ID is attached
    to any row of the reference, and the input order never affects the result.
    Agreement of histograms is necessary but cannot authenticate row identity.
    """
    roster = _keyed(roster, [], "cohort").index
    fields = FIRST if "p130709" in keyed and "p130709" in reference else FIRST[:1]
    source = _keyed(keyed, fields, "direct-key E11 export")
    if not roster.symmetric_difference(source.index).empty:
        raise ValueError("E11 must cover the same full roster, including null dates")
    a = _release_profile(source, fields)
    b = _release_profile(reference, fields)
    def counts(x):
        # A release comparison includes all null rows and preserves multiplicity.
        return x.value_counts(subset=fields, dropna=False, sort=False).sort_index()
    if not counts(a).equals(counts(b)):
        raise ValueError("E11 date/source profile differs from the reference release")
    return a.reindex(roster)


def clinical_dates(hospital, gp):
    """Accept inpatient diagnoses linked to episode starts and primary care rows.

    The hospital input joins diagnoses to episodes on both eid and ins_index.
    The two Read v3 lists differ and must be applied independently.
    """
    results = []
    for frame, day, code, is_hospital in [
        (hospital, "epistart", "diag_icd10", True),
        (gp, "event_dt", "read_3", False),
    ]:
        x = frame[["eid", day, code]].copy()
        x["eid"] = x.eid.astype("string")
        if not x.eid.str.fullmatch(r"[0-9]+", na=False).all():
            raise ValueError("A clinical row has a missing or invalid eid")
        x[day] = _day(x[day])
        x = x.loc[x[day].between("1950-01-01", "2025-12-31")]
        if is_hospital:
            prefix = x[code].astype("string").str[:3]
            incident = prefix.isin(["E08", "E09", "E11", "E13"])
            baseline = incident | prefix.eq("E10")
        else:
            baseline = x[code].isin(READ3["diabetes"])
            incident = x[code].isin(READ3["t2dm_only"])
        values = pd.DataFrame({
            "eid": x.eid,
            "diabetes_date": x[day].where(baseline),
            "t2dm_date": x[day].where(incident),
        })
        results.append(values.groupby("eid", sort=False).min())
    return pd.concat(results).groupby(level=0, sort=False).min().reset_index()


def _medication(values):
    if isinstance(values, (list, tuple, np.ndarray)):
        return any(int(x) == 3 for x in values if pd.notna(x))
    if pd.isna(values):
        return False
    raise ValueError("Use an array of treatment codes or null for each medication field")


def derive(roster, first_occurrence, reference, clinical):
    """Return the incidence cohort and aggregate audit counts, without writing data.

    Never reuse prevalent exclusions or the T2DM-specific roster from an earlier run.
    """
    required = ["baseline_date", "visit_date_i1", "death_date", "hba1c_i0",
                "hba1c_i1", "dm_doctor_i0", "med6177_i0", "med6153_i0"]
    x = _keyed(roster, required, "baseline roster")
    first = checked_first_occurrence(roster, first_occurrence, reference)
    x = x.join(first, validate="1:1").join(
        _keyed(clinical, ["diabetes_date", "t2dm_date"], "clinical dates"),
        how="left", validate="1:1")
    for col in ["baseline_date", "visit_date_i1", "death_date", "diabetes_date", "t2dm_date"]:
        x[col] = _day(x[col])
    for col in ["hba1c_i0", "hba1c_i1", "dm_doctor_i0"]:
        x[col] = pd.to_numeric(x[col], errors="raise")
    base = x.baseline_date
    if base.isna().any():
        raise ValueError("Missing recruitment date")
    medication = x.med6177_i0.map(_medication) | x.med6153_i0.map(_medication)
    other = (x.diabetes_date.le(base) | x.hba1c_i0.ge(48).fillna(False) |
             x.dm_doctor_i0.eq(1).fillna(False) | medication)
    excluded = other | x.p130708.le(base)
    repeat = x.hba1c_i1.ge(48).fillna(False)
    if (repeat & ~x.visit_date_i1.gt(base) & ~excluded).any():
        raise ValueError("Qualifying repeat HbA1c lacks a valid repeat date")
    incident = pd.DataFrame({
        "clinical": x.t2dm_date.where(x.t2dm_date.gt(base)),
        "first": x.p130708.where(x.p130708.gt(base)),
        "repeat": x.visit_date_i1.where(repeat),
    })
    earliest = incident.min(axis=1).where(~excluded)
    # Preserve the original event-priority rule. This is not a minimum of all dates.
    end = earliest.fillna(x.death_date).fillna(pd.Timestamp("2023-12-31"))
    days = (end - base).dt.days
    positive = ~excluded & days.gt(0)
    audit = {
        "starting": len(x), "prevalent": int(excluded.sum()),
        "prevalent_first_only": int((excluded & ~other).sum()),
        "nonpositive_time": int((~excluded & ~positive).sum()),
        "eligible": int(positive.sum()),
        "events": int((positive & earliest.notna()).sum()),
        "events_first_only": int((positive & incident["first"].notna() &
                                  incident[["clinical", "repeat"]].isna().all(axis=1)).sum()),
        "first_dates_after_death": int(x.p130708.gt(x.death_date).sum()),
        "events_after_death": int((positive & earliest.gt(x.death_date)).sum()),
        "events_after_administrative_date": int(
            (positive & earliest.gt(pd.Timestamp("2023-12-31"))).sum()),
        "first_special_future_date": int(x.p130708.eq(pd.Timestamp("2037-07-07")).sum()),
        "prevalent_incident_code_only": int((~excluded & x.t2dm_date.le(base)).sum()),
        "first_matches_clinical": int(x.p130708.eq(x.t2dm_date).sum()),
    }
    cohort = pd.DataFrame({"event": earliest.notna().astype(int),
                           "follow_up_years": days / 365.25}, index=x.index)
    return cohort.loc[positive].reset_index(), audit


def check_for_reporting(audit, *, direct_key_confirmed=False):
    """Screen for linkage and timing problems without changing the case definition."""
    if not direct_key_confirmed:
        raise ValueError("Verify the direct, same-release export and its participant keys")
    flags = ("first_dates_after_death", "events_after_death",
             "events_after_administrative_date", "first_special_future_date",
             "prevalent_incident_code_only")
    issues = {name: audit[name] for name in flags if audit[name]}
    if issues:
        raise ValueError(f"Resolve flagged source records before reporting: {issues}")


def panel_data(cohort, covariates, processed_markers, features, panel):
    """Align full QC-panel data to the newly derived cohort before Cox fitting."""
    if panel not in {"olink", "nmr"}:
        raise ValueError("Choose olink or nmr")
    if not features or len(set(features)) != len(features):
        raise ValueError("Provide unique marker names")
    y = _keyed(cohort, ["event", "follow_up_years"], "incident cohort")
    c = _keyed(covariates, PANEL + PC + (["smoking_status"] if panel == "olink" else []),
               "model covariates")
    m = _keyed(processed_markers, features, "reprocessed QC panel")
    if not y.index.difference(c.index).empty:
        raise ValueError("Missing covariate roster rows")
    frame = y.join(c, validate="1:1").join(m, how="inner", validate="1:1")
    controls = PANEL.copy()
    if panel == "olink":
        status = pd.to_numeric(frame.pop("smoking_status"), errors="raise")
        if not status.dropna().isin([0, 1, 2, -3]).all():
            raise ValueError("Unknown smoking status")
        frame = frame.loc[status.notna()].copy()
        for label, value in zip(SMOKING, [1, 2, -3]):
            frame[label] = status.loc[frame.index].eq(value).astype(int)
        controls += SMOKING
    controls += PC
    frame = frame.dropna(subset=controls)
    if not np.isfinite(frame[features + controls].to_numpy(dtype=float)).all():
        raise ValueError("Complete the prespecified panel processing first")
    return frame, controls
