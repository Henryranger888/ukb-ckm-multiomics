#!/usr/bin/env python3
"""
Representative omics -> continuous-outcome association (linear regression).

For every omics feature (protein or metabolite) an ordinary least-squares model
is fitted:

    outcome ~ feature + C1 + C2 + ... + Ck

where C1..Ck are the study covariates. Features are z-scored so the coefficient
is the effect per 1-SD increase. P-values across all features are corrected with
Benjamini-Hochberg FDR.

Input : one analysis table (CSV), one row per participant, with columns for the
        outcome, the covariates, and one column per omics feature.
Output: a tidy CSV with beta, SE, p and FDR for every feature.

Requires: pandas, numpy, statsmodels
"""

import os
import numpy as np
import pandas as pd
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

# --------------------------------------------------------------------------
# Configuration -- edit for your study
# --------------------------------------------------------------------------
DATA_DIR    = os.environ.get("UKB_DATA_DIR", "/path/to/data")
INPUT_FILE  = os.path.join(DATA_DIR, "analysis_table.csv")
OUTPUT_FILE = os.path.join(DATA_DIR, "linear_association_results.csv")

# Continuous outcome column (e.g. eGFR slope).
OUTCOME = "Y"

# Covariates entered into every model. Replace these symbols with the
# covariates used in your study (e.g. age, sex, genetic PCs, clinical factors).
COVARIATES = ["C1", "C2", "C3"]        # ... "Ck"

# Omics features to test. Leave as None to auto-detect every column whose name
# starts with FEATURE_PREFIX; otherwise give an explicit list.
FEATURES       = None
FEATURE_PREFIX = "feat_"

STANDARDIZE = True                      # z-score each feature before fitting
MIN_N       = 100                       # skip a feature with fewer complete cases


def zscore(x: pd.Series) -> pd.Series:
    return (x - x.mean()) / x.std(ddof=0)


def fit_feature(df: pd.DataFrame, feature: str) -> dict | None:
    """Fit outcome ~ feature + covariates; return the feature's effect."""
    cols = [OUTCOME, feature] + COVARIATES
    d = df[cols].dropna()
    if len(d) < MIN_N:
        return None

    y = d[OUTCOME].astype(float)
    x = d[[feature] + COVARIATES].astype(float).copy()
    if STANDARDIZE:
        x[feature] = zscore(x[feature])
    x = sm.add_constant(x)

    model = sm.OLS(y, x).fit()
    ci = model.conf_int().loc[feature]
    return {
        "feature": feature,
        "n": len(d),
        "beta": model.params[feature],
        "se": model.bse[feature],
        "ci_lower": ci[0],
        "ci_upper": ci[1],
        "p_value": model.pvalues[feature],
    }


def main() -> None:
    df = pd.read_csv(INPUT_FILE)

    features = FEATURES or [c for c in df.columns if c.startswith(FEATURE_PREFIX)]
    print(f"Testing {len(features)} features against '{OUTCOME}' "
          f"adjusted for {COVARIATES}")

    rows = [r for f in features if (r := fit_feature(df, f)) is not None]
    if not rows:
        print("No feature had enough complete cases.")
        return

    res = pd.DataFrame(rows)
    res["fdr"] = multipletests(res["p_value"], method="fdr_bh")[1]
    res = res.sort_values("p_value").reset_index(drop=True)
    res.to_csv(OUTPUT_FILE, index=False)

    n_sig = int((res["fdr"] < 0.05).sum())
    print(f"Saved {len(res)} results to {OUTPUT_FILE} ({n_sig} with FDR < 0.05)")


if __name__ == "__main__":
    main()
