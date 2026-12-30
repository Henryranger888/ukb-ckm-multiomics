"""Section 3.7. Compare kidney definitions, NCAN by race and untreated LDL-C."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter

import kidney
import validate as v


def interaction(frame):
    """Use the full kidney sample SD before restricting to Black and White participants."""
    z = v.standardize(frame.capped)
    d = frame.loc[frame.race.isin(["B", "W"]),
                  ["time", "event", "age", "male", "uacr", "baseline_egfr", "center"]].copy()
    d["black"] = frame.race.eq("B").astype(float)
    d["former"] = frame.smoking.eq(1).astype(float)
    d["current"] = frame.smoking.eq(2).astype(float)
    d["ncan"] = z
    d["interaction"] = d.ncan * d.black
    cells = d.groupby(["center", "black"], observed=True).event.agg(n="size", events="sum")
    counts = cells.n.unstack(fill_value=0)
    events = cells.events.unstack(fill_value=0)
    common = counts.index[counts.min(axis=1) > 0]
    rows = []
    for name, subset in [("all_centers", d),
                         ("centers_with_both_groups", d[d.center.isin(common)])]:
        if subset.black.nunique() != 2 or subset.groupby("black").event.sum().min() < 1:
            raise ValueError("Check NCAN interaction support by race and center")
        fit = CoxPHFitter(penalizer=0).fit(
            subset, "time", "event", strata="center",
            fit_options=dict(step_size=.2, precision=1e-12, r_precision=1e-14, max_steps=400))
        s = fit.summary.loc["interaction"]
        rows.append(dict(sample=name, n=len(subset), events=int(subset.event.sum()),
                         n_white=int(subset.black.eq(0).sum()), n_black=int(subset.black.sum()),
                         events_white=int(subset.loc[subset.black == 0, "event"].sum()),
                         events_black=int(subset.loc[subset.black == 1, "event"].sum()),
                         centers=subset.center.nunique(), centers_both_groups=len(common),
                         centers_both_events=int((events.min(axis=1) > 0).sum()),
                         HR_W=np.exp(fit.params_["ncan"]),
                         HR_B=np.exp(fit.params_["ncan"] + s["coef"]),
                         ratio_B_W=s["exp(coef)"], CI_low=s["exp(coef) lower 95%"],
                         CI_high=s["exp(coef) upper 95%"], wald_p=s["p"]))
    return pd.DataFrame(rows)


def ldl(data, proteins, ukb):
    """ARIC treatment inventory, retaining the capping and scaling from the full model."""
    rows = []
    for protein in proteins:
        frame, cov = v.prepare(data, protein, "ldl")
        design = v.design(frame, cov, "ldl", "full")
        for group, x in [("full", design), ("untreated", design[frame.lipid_treatment == 0])]:
            y = frame.loc[x.index, "y"].to_numpy(float)
            b, se, lo, hi, p = v.fit_linear(x, y, .01)
            rows.append(dict(protein=protein, aric_group=group, ARIC_N=len(x),
                             ARIC_b=b, ARIC_se=se, ARIC_lo=lo, ARIC_hi=hi, ARIC_P=p))
    # Both UKB off-treatment definitions are compared with the same ARIC inventory nonusers.
    ukb = ukb.assign(protein=ukb.feature.str.upper())
    ukb = ukb[ukb.protein.isin(proteins)].copy()
    groups = ["full", "untreated", "untreated_no_statin"]
    if (ukb.duplicated(["protein", "group"]).any()
            or set(zip(ukb.protein, ukb.group)) != {(p, g) for p in proteins for g in groups}):
        raise ValueError("Provide all three UKB contrasts from sensitivity.py with the statin flag")
    ukb["aric_group"] = ukb.group.replace({"untreated_no_statin": "untreated"})
    result = ukb.merge(pd.DataFrame(rows), on=["protein", "aric_group"], validate="many_to_one")
    result["same_direction"] = result.beta * result.ARIC_b > 0
    result["replication"] = result.same_direction & result.ARIC_P.lt(.05)
    return result


def compare(data, visits, codes, pairs, ukb_ldl):
    if "CIGT52" in data:
        smoke = v.visit5_smoking(data.CIGT52)
        if "smoking" in data and not np.allclose(smoke, data.smoking, equal_nan=True):
            raise ValueError("CIGT52 and harmonized smoking disagree")
        data = data.assign(smoking=smoke)
    data = data.drop(columns=v.PCS, errors="ignore")
    renal = pairs[pairs.trait == "kidney"]
    lipids = pairs.loc[pairs.trait == "ldl", "protein"]
    if not len(lipids) or lipids.duplicated().any() or "NCAN" not in set(renal.protein):
        raise ValueError("Supply the S43 kidney and LDL-C pairs")
    effects, tests, cohorts = [], [], []
    for rule in kidney.RULES:
        derived = kidney.derive_kidney(data, visits, codes, rule=rule)
        est = v.validate(derived, renal)
        frame, _ = v.prepare(derived, "NCAN", "kidney")
        cohorts.append(frame.set_index("key")[["time", "event"]].sort_index())
        effects.append(est.assign(definition=rule, hr=np.exp(est.b),
                                  low=np.exp(est.ci_low), high=np.exp(est.ci_high)))
        tests.append(interaction(frame).assign(definition=rule))
    a, b = cohorts
    if not a.index.equals(b.index):
        raise ValueError("Kidney definitions produced different NCAN risk sets")
    x, y = a.event.eq(1), b.event.eq(1)
    overlap = pd.DataFrame([dict(n=len(a), both=(x & y).sum(), primary_only=(x & ~y).sum(),
                                 paired_only=(~x & y).sum(), neither=(~x & ~y).sum(),
                                 both_different_time=(x & y & a.time.ne(b.time)).sum())])
    return {"kidney_estimates": pd.concat(effects), "kidney_overlap": overlap,
            "NCAN_interactions": pd.concat(tests), "LDL_comparisons": ldl(data, lipids, ukb_ldl)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ["aric", "visits", "hospital", "pairs", "ukb_ldl", "output_dir"]:
        parser.add_argument(field, type=Path)
    args = parser.parse_args()
    results = compare(pd.read_csv(args.aric, dtype={"key": str}),
                      pd.read_csv(args.visits, dtype={"key": str}),
                      pd.read_csv(args.hospital, dtype={"key": str, "code": str}),
                      pd.read_csv(args.pairs), pd.read_csv(args.ukb_ldl))
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for name, table in results.items():
        table.to_csv(args.output_dir / (name + ".csv"), index=False)


if __name__ == "__main__":
    main()
