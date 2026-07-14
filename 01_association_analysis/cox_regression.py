#!/usr/bin/env python3
"""
Representative omics -> time-to-event association (Cox proportional hazards).

For every omics feature (protein or metabolite) a Cox model is fitted:

    Surv(time, event) ~ feature + C1 + C2 + ... + Ck

where C1..Ck are the study covariates. Features are z-scored so the hazard ratio
is per 1-SD increase. P-values across all features are corrected with
Benjamini-Hochberg FDR.

Input : one analysis table (CSV), one row per participant, with a follow-up time
        column, a 0/1 event column, the covariates, and one column per feature.
Output: a tidy CSV with logHR, HR, 95% CI, p and FDR for every feature.

Requires: pandas, numpy, lifelines
"""

import os
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from statsmodels.stats.multitest import multipletests

# --------------------------------------------------------------------------
# Configuration -- edit for your study
# --------------------------------------------------------------------------
DATA_DIR    = os.environ.get("UKB_DATA_DIR", "/path/to/data")
INPUT_FILE  = os.path.join(DATA_DIR, "analysis_table.csv")
OUTPUT_FILE = os.path.join(DATA_DIR, "cox_association_results.csv")

TIME_COL  = "follow_up_years"          # time to event or censoring (> 0)
EVENT_COL = "event"                    # 1 = event, 0 = censored

# Covariates entered into every model. Replace these symbols with the
# covariates used in your study (e.g. age, sex, genetic PCs, clinical factors).
COVARIATES = ["C1", "C2", "C3"]        # ... "Ck"

# Omics features to test. Leave as None to auto-detect every column whose name
# starts with FEATURE_PREFIX; otherwise give an explicit list.
FEATURES       = None
FEATURE_PREFIX = "feat_"

STANDARDIZE = True                      # z-score each feature before fitting
PENALIZER   = 0.0                       # L2 penalty; raise if models fail to converge
MIN_EVENTS  = 10                        # skip a feature with fewer events


def zscore(x: pd.Series) -> pd.Series:
    return (x - x.mean()) / x.std(ddof=0)


def fit_feature(df: pd.DataFrame, feature: str) -> dict | None:
    """Fit Surv(time, event) ~ feature + covariates; return the feature's HR."""
    cols = [TIME_COL, EVENT_COL, feature] + COVARIATES
    d = df[cols].dropna()
    d = d[d[TIME_COL] > 0]
    if d[EVENT_COL].sum() < MIN_EVENTS:
        return None

    if STANDARDIZE:
        d = d.copy()
        d[feature] = zscore(d[feature])

    cph = CoxPHFitter(penalizer=PENALIZER)
    cph.fit(d, duration_col=TIME_COL, event_col=EVENT_COL)
    s = cph.summary.loc[feature]
    return {
        "feature": feature,
        "n": len(d),
        "n_events": int(d[EVENT_COL].sum()),
        "log_hr": s["coef"],
        "hr": s["exp(coef)"],
        "hr_lower": s["exp(coef) lower 95%"],
        "hr_upper": s["exp(coef) upper 95%"],
        "se": s["se(coef)"],
        "p_value": s["p"],
    }


def main() -> None:
    df = pd.read_csv(INPUT_FILE)

    features = FEATURES or [c for c in df.columns if c.startswith(FEATURE_PREFIX)]
    print(f"Testing {len(features)} features against "
          f"Surv({TIME_COL}, {EVENT_COL}) adjusted for {COVARIATES}")

    rows = []
    for f in features:
        try:
            r = fit_feature(df, f)
        except Exception as e:                 # convergence / singular design
            print(f"  skip {f}: {e}")
            r = None
        if r is not None:
            rows.append(r)

    if not rows:
        print("No feature had enough events to fit.")
        return

    res = pd.DataFrame(rows)
    res["fdr"] = multipletests(res["p_value"], method="fdr_bh")[1]
    res = res.sort_values("p_value").reset_index(drop=True)
    res.to_csv(OUTPUT_FILE, index=False)

    n_sig = int((res["fdr"] < 0.05).sum())
    print(f"Saved {len(res)} results to {OUTPUT_FILE} ({n_sig} with FDR < 0.05)")


if __name__ == "__main__":
    main()
