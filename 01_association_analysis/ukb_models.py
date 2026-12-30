"""Prepare and fit one UKB trait and panel. Input schemas are in README.md."""

import argparse

import numpy as np
import pandas as pd

import cox_regression
import linear_regression

PANELS = ("olink", "nmr")
NONRENAL = ("bmi", "hdl", "ldl", "tg", "sbp", "dbp")
LINEAR = (*NONRENAL, "egfr", "uacr", "slope")
COX = ("cad", "cad_egfr_subset", "cad_egfr", "t2dm", "kidney_event", "kidney_no_ckd")
BASE = ["sex", "age_at_baseline", *(f"pc{i}" for i in range(1, 11))]
UACR = "uacr_mg_g_i0"
GFR = "baseline_egfr"
SMOKING = {"former": 1, "current": 2, "declined": -3}


def prepare(df, panel, trait):
    """Return the clinical risk set and ordered covariate names, retaining markers.

    Inputs must be unique by participant. Preserve the source matrix and row
    index. When all rows qualify, avoid copying the large biomarker block.
    """
    if panel not in PANELS or trait not in LINEAR + COX:
        raise ValueError("Unknown panel or trait")
    if not df.columns.is_unique or not df.index.is_unique:
        raise ValueError("Check for duplicate columns and participant rows")
    for key in ("id", "eid"):
        if key in df and (df[key].isna().any() or not df[key].is_unique):
            raise ValueError(f"Missing or duplicate participant key in {key}")
    frame = df.copy(deep=False)
    cov = BASE.copy()
    keep = pd.Series(True, index=df.index)
    if panel == "olink":
        smoke = pd.to_numeric(df["smoking_status"].replace(r"^\s*$", np.nan, regex=True))
        if not smoke.dropna().isin([0, *SMOKING.values()]).all():
            raise ValueError("Expected 0, 1, 2, -3 or missing for smoking_status")
        keep &= smoke.notna()
        for column, code in SMOKING.items():
            frame[column] = smoke.eq(code).astype(float)
            cov.append(column)

    if trait in NONRENAL:
        y = df[f"{trait}_baseline"].astype(float)
        if trait in ("ldl", "sbp", "dbp"):
            drug = "lipid" if trait == "ldl" else "bp"
            treated = df[f"baseline_{drug}_lowering_drug"]
            if not treated.dropna().isin([0, 1]).all():
                raise ValueError("Medication flags must be binary or missing")
            keep &= treated.notna()
            adjusted = y / 0.7 if trait == "ldl" else y + (15 if trait == "sbp" else 10)
            y = y.where(treated.ne(1), adjusted)
        frame["_outcome"] = y
    elif trait in ("egfr", "uacr", "slope"):
        frame["_outcome"] = df[{"egfr": GFR, "uacr": UACR, "slope": "slope"}[trait]]
        cov.append(GFR if trait == "uacr" else UACR)
    elif trait in ("kidney_event", "kidney_no_ckd"):
        cov += [UACR, GFR]
        keep &= df[GFR].ge(15)
        if trait == "kidney_no_ckd":
            keep &= df[GFR].ge(60) & df[UACR].lt(30)
    elif trait in ("cad_egfr_subset", "cad_egfr"):
        keep &= np.isfinite(df[GFR])
        if trait == "cad_egfr":
            cov.append(GFR)

    if trait in COX:
        if not df.event.dropna().isin([0, 1]).all():
            raise ValueError("Events must be coded 0, 1 or missing")
        keep &= df.days.gt(0)
    required = cov + (["days", "event"] if trait in COX else ["_outcome"])
    for name in required:
        keep &= np.isfinite(frame[name])
    keep = keep.fillna(False)
    if not keep.any():
        raise ValueError("No participants pass the clinical eligibility rules")
    if panel == "olink" and not frame.loc[keep, "declined"].any():
        cov.remove("declined")
    return (frame if keep.all() else frame.loc[keep]), cov


def run(df, features, panel, trait, fast=False):
    """Fit the clinical model and compute BH q values across this feature list."""
    features = list(features)
    frame, cov = prepare(df, panel, trait)
    cox = trait in COX
    response = ["days", "event"] if cox else ["_outcome"]
    if not features or len(set(features)) != len(features) or set(features) & set(cov + response):
        raise ValueError("Supply distinct biomarker names separate from model columns")
    standardized = panel == "olink" and trait in ("bmi", "hdl", "tg")
    normal_ci = panel == "olink" and trait in NONRENAL
    if fast:
        from fast_screen import fit
        result = fit(frame, features, cov, response[0], "cox" if cox else "linear",
                     standardized=standardized, normal_ci=normal_ci)
    elif cox:
        result = cox_regression.run(frame, features, "days", "event", cov,
                                    penalizer=0, unpenalized=False)
    else:
        model = "standardized-ridge" if standardized else "ridge"
        result = linear_regression.run(frame, features, "_outcome", cov, penalizer=0.01,
                                       model=model, normal_ci=normal_ci)
    rename = {"log_hr": "beta", "n_events": "events", "p_value": "p", "fdr": "q",
              "ci_lower": "ci_lo", "ci_upper": "ci_hi", "hr_lower": "ci_lo",
              "hr_upper": "ci_hi"}
    result = result.rename(columns=rename)
    if len(result) != len(features) or result[["beta", "se", "p", "q"]].isna().any().any():
        raise ValueError("Incomplete screen. Check the marker matrix and convergence before reporting FDR")
    return result[["feature", "n", "beta", "se", *(["events", "hr"] if cox else []),
                   "ci_lo", "ci_hi", "p", "q"]]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel", choices=PANELS, required=True)
    parser.add_argument("--trait", choices=LINEAR + COX, required=True)
    parser.add_argument("--input", required=True)
    parser.add_argument("--features", nargs="+", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--fast", action="store_true")
    args = parser.parse_args()
    result = run(pd.read_csv(args.input), args.features, args.panel, args.trait, fast=args.fast)
    result.to_csv(args.output, index=False)


if __name__ == "__main__":
    main()
