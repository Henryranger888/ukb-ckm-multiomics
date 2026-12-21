#!/usr/bin/env python3
"""Cox proportional hazards models for a single endpoint and omics layer.

    Surv(time, event) ~ feature + C1 + C2 + ... + Ck

Supply one row per eligible participant, positive follow-up times, a binary
event indicator, numeric covariates and preprocessed biomarkers. Each model
uses complete cases for that feature. HRs are per sample SD of the feature.

The UK Biobank screen uses the lifelines L2 penalty of 0.01. The weight of
the penalty scales with sample size. The script also fits each feature on
the same rows with zero penalty and writes these estimates in *_unpen
columns. Benjamini-Hochberg adjustment is separate for each set of fits.
"""

import argparse
import os
import warnings

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.exceptions import ConvergenceError, ConvergenceWarning
from statsmodels.stats.multitest import multipletests

# --------------------------------------------------------------------------
# Configuration -- edit here or override on the command line
# --------------------------------------------------------------------------
DATA_DIR    = os.environ.get("UKB_DATA_DIR", "/path/to/data")
INPUT_FILE  = os.path.join(DATA_DIR, "analysis_table.csv")
OUTPUT_FILE = os.path.join(DATA_DIR, "cox_association_results.csv")

TIME_COL       = "follow_up_years"
EVENT_COL      = "event"
COVARIATES     = ["C1", "C2", "C3"]
FEATURES       = None                  # optional list instead of prefix matching
FEATURE_PREFIX = "feat_"
PENALIZER      = 0.01
MIN_N          = 100
MIN_EVENTS     = 10


def fit_feature(df, feature, time_col, event_col, covariates, penalizer, unpenalized=True):
    """Fit the screen and optional refit independently on the same risk set."""
    cols = [time_col, event_col, feature, *covariates]
    d = df[cols].replace([np.inf, -np.inf], np.nan).dropna()
    d = d.loc[d[time_col] > 0].copy()
    if len(d) < MIN_N or d[event_col].sum() < MIN_EVENTS:
        return None
    sd = d[feature].std(ddof=1)
    if sd == 0:
        return None
    d[feature] = (d[feature] - d[feature].mean()) / sd

    row = {"feature": feature, "n": len(d), "n_events": int(d[event_col].sum()),
           "penalizer": penalizer}
    fits = [("", penalizer)]
    if unpenalized and penalizer > 0:
        fits.append(("_unpen", 0.0))
    for suffix, penalty in fits:
        model = CoxPHFitter(penalizer=penalty)
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("error", ConvergenceWarning)
                model.fit(d, duration_col=time_col, event_col=event_col, batch_mode=True,
                          fit_options={"precision": 1e-12, "r_precision": 1e-14,
                                       "step_size": 0.08, "max_steps": 250})
            s = model.summary.loc[feature]
            row.update({
                f"log_hr{suffix}": s["coef"],
                f"hr{suffix}": s["exp(coef)"],
                f"hr_lower{suffix}": s["exp(coef) lower 95%"],
                f"hr_upper{suffix}": s["exp(coef) upper 95%"],
                f"se{suffix}": s["se(coef)"],
                f"p_value{suffix}": s["p"],
            })
        except (ConvergenceError, ConvergenceWarning, np.linalg.LinAlgError) as exc:
            # An unsuccessful refit must leave a successful screen intact.
            for name in ("log_hr", "hr", "hr_lower", "hr_upper", "se", "p_value"):
                row[name + suffix] = np.nan
            warnings.warn(f"{feature} (penalty {penalty}) failed to converge. {exc}")
    return row


def run(df, features, time_col, event_col, covariates, penalizer, unpenalized=True):
    if not np.isfinite(penalizer) or penalizer < 0:
        raise ValueError("The penalty must be finite and nonnegative.")
    if not df[event_col].dropna().isin([0, 1]).all():
        raise ValueError("The event column must contain only 0, 1 or missing values.")
    cols = [time_col, event_col, *covariates, *features]
    if len(set(cols)) != len(cols):
        raise ValueError("Time, event, covariate and feature columns must be distinct.")

    rows = []
    for feature in features:
        row = fit_feature(df, feature, time_col, event_col, covariates, penalizer, unpenalized)
        if row is not None:
            rows.append(row)
    res = pd.DataFrame(rows)
    if res.empty:
        return res
    for suffix in ("", "_unpen"):
        col = f"p_value{suffix}"
        if col not in res:
            continue
        valid = res[col].notna()
        res[f"fdr{suffix}"] = np.nan
        res[f"neg_log10_p{suffix}"] = np.nan
        if valid.any():
            p = res.loc[valid, col]
            res.loc[valid, f"fdr{suffix}"] = multipletests(p, method="fdr_bh")[1]
            with np.errstate(divide="ignore"):
                res.loc[valid, f"neg_log10_p{suffix}"] = np.minimum(-np.log10(p), 500)
    return res.sort_values("p_value").reset_index(drop=True)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--input", default=INPUT_FILE)
    ap.add_argument("--output", default=OUTPUT_FILE)
    ap.add_argument("--time-col", default=TIME_COL)
    ap.add_argument("--event-col", default=EVENT_COL)
    ap.add_argument("--covariates", nargs="*", default=COVARIATES)
    ap.add_argument("--features", nargs="+", default=FEATURES)
    ap.add_argument("--feature-prefix", default=FEATURE_PREFIX)
    ap.add_argument("--penalizer", type=float, default=PENALIZER)
    ap.add_argument("--no-unpenalized", action="store_true", help="skip the second fit")
    a = ap.parse_args()

    df = pd.read_csv(a.input)
    features = a.features or [c for c in df.columns if c.startswith(a.feature_prefix)]
    res = run(df, features, a.time_col, a.event_col, a.covariates, a.penalizer,
              unpenalized=not a.no_unpenalized)
    if res.empty or res["p_value"].isna().all():
        ap.error("No valid screening estimates. Check the feature names, events and covariates.")
    res.to_csv(a.output, index=False)
    print(f"Saved {len(res)} of {len(features)} features to {a.output}")


if __name__ == "__main__":
    main()
