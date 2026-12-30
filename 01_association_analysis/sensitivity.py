"""Compare two complete model screens and examine LDL-C in untreated participants."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from linear_regression import ridge_fit
from ukb_models import prepare

# UKB field 20003, instance 0. Supply all array entries for each participant.
STATINS = {1140861958, 1140861970, 1140864592, 1140881748, 1140888594,
           1140888648, 1141146138, 1141146234, 1141188146, 1141192410,
           1141192414, 1141200040}


def statin_flag(medications):
    """One row per linked participant, numeric medication-code columns only."""
    if not medications.index.is_unique or not len(medications.columns):
        raise ValueError("Supply a participant-indexed medication matrix")
    return medications.apply(pd.to_numeric).isin(STATINS).any(axis=1)


def link_statins(ldl, medications):
    """Join prepared S5 and the recruitment medication arrays by participant ID."""
    if "statin" in ldl:
        raise ValueError("Provide the unmerged S5 table when using medication arrays")
    for frame in (ldl, medications):
        if "eid" not in frame or frame.eid.isna().any() or not frame.eid.is_unique:
            raise ValueError("Supply a unique, nonmissing eid in each file")
    flags = statin_flag(medications.set_index("eid")).rename("statin")
    result = ldl.join(flags, on="eid", validate="one_to_one")
    if result.statin.isna().all():
        raise ValueError("No linked medication records. Check the participant IDs")
    return result


def untreated_ldl(df, features):
    """Selected Olink contrasts per SD in the full LDL-C cohort, nominal P values.

    Include a 0/1 statin flag to additionally exclude medication-coded statin users.
    Absence of a linked medication record should remain missing.
    """
    full, cov = prepare(df, "olink", "ldl")
    off = full.baseline_lipid_lowering_drug.eq(0)
    masks = {"full": off.notna(), "untreated": off}
    if "statin" in full:
        if not full.statin.dropna().isin([0, 1]).all():
            raise ValueError("Expected a binary statin indicator")
        masks["untreated_no_statin"] = off & full.statin.eq(0)
    records = []
    for feature in features:
        x = full[feature].astype(float)
        if not np.isfinite(x).all() or x.std(ddof=0) == 0:
            raise ValueError("Check the prepared LDL-C marker matrix")
        z = (x - x.mean()) / x.std(ddof=0)
        for group, mask in masks.items():
            c = full.loc[mask, cov].to_numpy(float)
            X = np.column_stack([np.ones(len(c)), z[mask], c])
            y = full.loc[mask, "_outcome"].to_numpy(float)
            if len(y) <= X.shape[1]:
                raise ValueError("Insufficient observations in LDL-C subgroup")
            beta, se, dof = ridge_fit(y, X, 0.01)
            b, s = beta[1], se[1]
            records.append(dict(feature=feature, group=group, n=len(y), beta=b, se=s,
                                ci_lo=b-1.96*s, ci_hi=b+1.96*s, p=2*stats.t.sf(abs(b/s), dof)))
    return pd.DataFrame(records)


def compare(reference, alternative):
    """Join by feature, retaining the q values computed in each full screen."""
    a, b = [x.set_index("feature", verify_integrity=True) for x in (reference, alternative)]
    if not a.index.symmetric_difference(b.index).empty:
        raise ValueError("Mismatched feature lists")
    b = b.loc[a.index]
    for x in (a, b):
        if not np.isfinite(x[["beta", "q"]]).all().all():
            raise ValueError("Missing estimates")
    both = a.add_suffix("_ref").join(b.add_suffix("_alt"))
    both["change_log_hr"] = b.beta - a.beta
    both["closer_to_null"] = b.beta.abs().lt(a.beta.abs())
    both["sign_change"] = (a.beta * b.beta).lt(0)
    both["significant_ref"] = a.q.lt(0.05)
    both["significant_alt"] = b.q.lt(0.05)
    return both.reset_index()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path, help="Directory of run_panel.py CSV outputs")
    parser.add_argument("dest", type=Path)
    parser.add_argument("--ldl", type=Path, help="S5 parquet, optionally including statin")
    parser.add_argument("--medications", type=Path, help="Parquet with eid and field 20003 baseline arrays")
    parser.add_argument("--features", nargs="+")
    args = parser.parse_args()
    if args.medications and not args.ldl:
        parser.error("--medications requires --ldl")
    args.dest.mkdir(exist_ok=True, parents=True)
    for first, second in [("S39base", "S39egfr"), ("S19", "S40p"), ("S20", "S40m")]:
        tables = [pd.read_csv(args.results / (key + ".csv")) for key in (first, second)]
        compare(*tables).to_csv(args.dest / (second + "_paired.csv"), index=False)
    if args.ldl:
        if not args.features:
            parser.error("Supply the LDL-C markers with --features")
        ldl = pd.read_parquet(args.ldl)
        if args.medications:
            ldl = link_statins(ldl, pd.read_parquet(args.medications))
        out = untreated_ldl(ldl, args.features)
        out.to_csv(args.dest / "LDL_selected.csv", index=False)


if __name__ == "__main__":
    main()
