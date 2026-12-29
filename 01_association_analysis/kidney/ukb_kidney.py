"""Derive UK Biobank eGFR slope and composite kidney events from harmonized records."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


# OMOP procedure concepts for dialysis treatment and access procedures.
DIALYSIS = {
    4120120, 4032243, 4324124, 4146536, 4108838, 4080242, 4080169, 4323627,
    4140007, 4338539, 4107732, 4140589, 4335329, 4156957, 4300838, 4325212,
    4229839, 4086914, 4021014, 4021037, 4030831, 4280208,
}


def egfr(creatinine, age, female, cystatin=None):
    """2021 CKD-EPI equations. Creatinine in micromol/L, cystatin C in mg/L."""
    r = creatinine / 88.4 / np.where(female, 0.7, 0.9)
    if cystatin is None:
        return (142 * np.minimum(1, r) ** np.where(female, -0.241, -0.302)
                * np.maximum(1, r) ** -1.2 * 0.9938 ** age * np.where(female, 1.012, 1))
    c = cystatin / 0.8
    return (135 * np.minimum(1, r) ** np.where(female, -0.219, -0.144)
            * np.maximum(1, r) ** -0.544 * np.minimum(1, c) ** -0.323
            * np.maximum(1, c) ** -0.778 * 0.9961 ** age * np.where(female, 0.963, 1))


def earliest(*dates):
    return pd.concat(dates, axis=1).min(axis=1)


def primary_care_creatinine(gp):
    """Return one serum creatinine value per participant and day for both outcomes."""
    gp = gp.loc[gp.date.dt.year.between(1990, 2017)]
    if {"read_2", "read_3", "value1", "value2"}.issubset(gp.columns):
        serum = gp.read_2.eq("44J3.") | gp.read_3.isin(["XE2q5", "44J3.", ".44J3"])
        labs = gp.loc[serum, ["id", "date", "value1", "value2"]].copy()
        labs["cr"] = pd.to_numeric(labs.value1, errors="coerce").fillna(
            pd.to_numeric(labs.value2, errors="coerce"))
        labs = labs.loc[labs.cr.between(10, 1500)]
        return labs.groupby(["id", "date"], as_index=False, sort=False).cr.median()

    # Prepared daily medians may be labelled cr or slope_cr.
    column = "cr" if "cr" in gp else "slope_cr"
    if column not in gp:
        raise ValueError("Supply Read codes and values or daily creatinine in cr")
    if gp.duplicated(["id", "date"]).any():
        raise ValueError("Supply one daily median per participant and day")
    return gp.loc[gp[column].between(10, 1500), ["id", "date", column]].rename(
        columns={column: "cr"})


def prepare_labs(base, gp, slope):
    """Prefer the repeat assessment over a primary care result on the same day."""
    repeat_cr = base.repeat_cr if slope else base.repeat_cr.fillna(base.repeat_alt)
    visit = pd.DataFrame({"date": base.repeat_date, "age": base.repeat_age,
                          "cr": repeat_cr, "cy": base.repeat_cy}).reset_index()
    primary = gp.copy()
    primary["age"] = (primary.id.map(base.age) + primary.date.dt.year
                      - primary.id.map(base.baseline_date.dt.year))
    labs = pd.concat([visit, primary], ignore_index=True).dropna(subset=["cr", "date"])
    labs = labs.drop_duplicates(["id", "date"]).join(base[["female", "baseline_date"]], on="id")
    labs["egfr_cr"] = egfr(labs.cr, labs.age, labs.female)
    return labs


def slopes(base, gp):
    labs = prepare_labs(base, gp, slope=True)
    late = labs.date.ge(labs.id.map(base.baseline_date + pd.DateOffset(years=3)))
    late &= labs.date.le(labs.id.map(base.end))
    last = labs[late].sort_values("date").drop_duplicates("id", keep="last").set_index("id")
    b = base.reindex(last.index)
    dual = b.cy.gt(0) & last.cy.gt(0)
    initial = egfr(b.cr, b.age, b.female, b.cy).where(dual, egfr(b.cr, b.age, b.female))
    final = egfr(last.cr, last.age, last.female, last.cy).where(dual, last.egfr_cr)
    years = (last.date - b.baseline_date).dt.days / 365.25
    return pd.DataFrame({"slope": (final - initial) / years, "years": years,
                         "combined_both": dual, "uacr": b.uacr}).dropna()


def events(base, gp, records):
    # Use a nearby primary care result only when both baseline assays are missing.
    near = gp.join(base.baseline_date, on="id")
    near = near[near.date.between(near.baseline_date - pd.DateOffset(months=2),
                                  near.baseline_date + pd.DateOffset(months=1))].copy()
    near["distance"] = (near.date - near.baseline_date).abs()
    near = near.sort_values(["id", "distance", "date"]).drop_duplicates("id")
    near = near.set_index("id").reindex(base.index)
    cr = base.cr.fillna(base.alt)
    use_gp = cr.isna() & near.cr.notna()
    cr = cr.fillna(near.cr)
    start = base.baseline_date.mask(use_gp & near.date.gt(base.baseline_date), near.date)
    end = earliest(base.end, base.baseline_date + pd.DateOffset(years=10))
    end = end.clip(upper=pd.Timestamp("2022-05-31"))
    cr_only = egfr(cr, base.age, base.female)
    adjustment = egfr(cr, base.age, base.female, base.cy.mask(use_gp)).fillna(cr_only)

    def in_window(rows):
        return rows.date.gt(rows.id.map(start)) & rows.date.le(rows.id.map(end))

    def first(rows):
        return rows.groupby("id").date.min().reindex(base.index)

    labs = prepare_labs(base, gp, slope=False)
    labs = labs[in_window(labs)]
    decline = first(labs[labs.egfr_cr.le(0.60 * labs.id.map(cr_only))])
    code = records.code.astype(str).str.replace(".", "", regex=False).str.upper()
    qualifying = code.isin(["N185", "N180", "Z940", "DIALYSIS"])
    qualifying |= pd.to_numeric(records.code, errors="coerce").isin(DIALYSIS)
    codes = records[qualifying]
    prior = first(codes[codes.date.le(codes.id.map(base.baseline_date))])
    incident = first(codes[in_window(codes)])
    outcome = earliest(decline, incident)
    contact = earliest(base.contact_date, base.death_date, first(labs), incident)
    follow_up = (outcome.fillna(end) - base.baseline_date).dt.days
    at_risk = (prior.isna() & adjustment.ge(15) & contact.le(end) & follow_up.gt(30))
    df = pd.DataFrame({"days": follow_up - 30, "event": outcome.notna().astype(int),
                       "baseline_egfr": adjustment, "uacr": base.uacr})
    df["without_ckd"] = adjustment.ge(60) & base.uacr.lt(30)
    return df[at_risk].dropna()


def build(roster, gp, records):
    if roster.id.isna().any() or not roster.id.is_unique:
        raise ValueError("Supply one nonmissing key per participant")
    base = roster.set_index("id").copy()
    base = base.dropna(subset=["baseline_date", "age", "female"])
    if not base.female.isin([0, 1]).all():
        raise ValueError("Code female as 0 or 1")
    base["female"] = base.female.astype(bool)
    base["end"] = earliest(base.death_date, base.loss_date).fillna(pd.Timestamp("2025-12-31"))
    gp = primary_care_creatinine(gp.loc[gp.id.isin(base.index)])
    return slopes(base, gp), events(base, gp, records)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("roster", type=Path)
    parser.add_argument("primary_care", type=Path)
    parser.add_argument("records", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()

    def read(path, dates):
        data = pd.read_csv(path, dtype={"id": str, "code": str})
        for col in dates:
            data[col] = pd.to_datetime(data[col])
        return data

    dates = ["baseline_date", "repeat_date", "death_date", "loss_date", "contact_date"]
    slope, event = build(read(args.roster, dates), read(args.primary_care, ["date"]),
                         read(args.records, ["date"]))
    args.out.mkdir(exist_ok=True, parents=True)
    slope.to_csv(args.out / "egfr_slope.csv")
    event.to_csv(args.out / "kidney_event.csv")


if __name__ == "__main__":
    main()
