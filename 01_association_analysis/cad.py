"""Derive incident UK Biobank coronary disease from linked inpatient records."""

import argparse

import pandas as pd

from kidney.ukb_kidney import egfr


CAD_CODES = {"I20", "I21", "I22", "I23", "I24", "I25"}
KEY = ["id", "ins_index"]


def cad_keys(diagnoses):
    """Use all diagnosis positions, one row per qualifying inpatient episode."""
    codes = diagnoses.diag_icd10.str.strip().str.upper().str[:3]
    return diagnoses.loc[codes.isin(CAD_CODES), KEY].drop_duplicates()


def build(roster, episodes, diagnoses):
    """Return positive follow-up days and event status, indexed by roster ID.

    Include participants without hospital records. If recruitment cr, cy, age
    and female are supplied, also return the matched-analysis eGFR covariate.
    """
    if roster.id.isna().any() or not roster.id.is_unique:
        raise ValueError("Supply one nonmissing ID per participant")
    base = roster.set_index("id")
    baseline = pd.to_datetime(base.baseline_date)
    if baseline.isna().any():
        raise ValueError("Missing baseline date")
    keys = cad_keys(diagnoses)
    keys = keys[keys.id.isin(base.index)]
    if keys.ins_index.isna().any():
        raise ValueError("Missing episode key for a CAD diagnosis")
    linked = keys.merge(episodes[KEY + ["epistart", "admidate"]], on=KEY,
                        how="left", validate="one_to_one")
    date = pd.to_datetime(linked.epistart).fillna(pd.to_datetime(linked.admidate))
    if not date.between("1950-01-01", "2025-12-31").all():
        raise ValueError("Check unlinked episodes, missing dates or dates outside the source window")
    first = date.groupby(linked.id).min().reindex(base.index)
    end = pd.concat([pd.to_datetime(base.death_date), pd.to_datetime(base.loss_date)],
                    axis=1).min(axis=1)
    cap = pd.Timestamp("2022-05-31")
    end = end.fillna(cap).clip(upper=cap)
    event = first.gt(baseline) & first.le(end)
    days = (first.where(event, end) - baseline).dt.days
    result = pd.DataFrame({"days": days, "event": event.astype(int)})
    if {"cr", "cy", "age", "female"}.issubset(base):
        if not base.female.isin([0, 1]).all():
            raise ValueError("Code female as 0 or 1")
        cr_only = egfr(base.cr, base.age, base.female)
        result["baseline_egfr"] = egfr(base.cr, base.age, base.female, base.cy).fillna(cr_only)
    return result[~first.le(baseline) & days.gt(0)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("roster")
    parser.add_argument("episodes")
    parser.add_argument("diagnoses")
    parser.add_argument("output")
    args = parser.parse_args()
    roster = pd.read_csv(args.roster, dtype={"id": str})
    # Restrict the many inpatient rows to relevant keys before joining dates.
    def chunks(path, cols):
        return pd.read_csv(path, dtype={"id": str, "ins_index": str, "diag_icd10": str},
                           usecols=KEY + cols, chunksize=250_000)
    rows = []
    for chunk in chunks(args.diagnoses, ["diag_icd10"]):
        matched = chunk.id.isin(roster.id) & chunk.diag_icd10.str.strip().str.upper().str[:3].isin(CAD_CODES)
        rows.append(chunk.loc[matched])
    diagnoses = pd.concat(rows, ignore_index=True)
    keys = cad_keys(diagnoses)
    episodes = pd.concat((part.merge(keys, on=KEY) for part in
                          chunks(args.episodes, ["epistart", "admidate"])), ignore_index=True)
    build(roster, episodes, diagnoses).to_csv(args.output)


if __name__ == "__main__":
    main()
