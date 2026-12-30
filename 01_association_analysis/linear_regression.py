#!/usr/bin/env python3
"""Linear models for a single continuous outcome and omics layer.

    outcome ~ feature + C1 + C2 + ... + Ck

Supply one row per eligible participant, the analysis outcome (including any
medication adjustment), numeric covariates and preprocessed biomarkers.

Both models add 0.01 to the diagonal of X'X, including the intercept.
By default, features are scaled by their population SD and the outcome
and covariates retain their supplied units.

For proteomic BMI, HDL-C and triglycerides use --model standardized-ridge.
The feature, outcome, age and genetic PCs are scaled by their sample SDs.
For all Olink models use sex and separate former, current and declined
smoking indicators, with never as reference. Omit smoking in NMR models.
Use separate columns for thyroglobulin (tg) and triglycerides (tg_baseline).

Use --normal-ci for the 1.96 x SE limits in the six nonrenal protein tables.
Other models use Student t limits by default. P values use the t distribution
in both cases.
"""

import argparse
import os
import warnings

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

# --------------------------------------------------------------------------
# Configuration -- edit here or override on the command line
# --------------------------------------------------------------------------
DATA_DIR    = os.environ.get("UKB_DATA_DIR", "/path/to/data")
INPUT_FILE  = os.path.join(DATA_DIR, "analysis_table.csv")
OUTPUT_FILE = os.path.join(DATA_DIR, "linear_association_results.csv")

OUTCOME        = "Y"
COVARIATES     = ["C1", "C2", "C3"]
FEATURES       = None                  # optional list instead of prefix matching
FEATURE_PREFIX = "feat_"
PENALIZER      = 0.01
MIN_N          = 100


def ridge_fit(y, X, penalizer):
    """Return coefficients, standard errors and residual degrees of freedom."""
    n, p = X.shape
    gram = X.T @ X
    A = gram + penalizer * np.eye(p)
    beta = np.linalg.solve(A, X.T @ y)
    residual = y - X @ beta
    sigma2 = (residual @ residual) / (n - p)
    inv = np.linalg.inv(A)
    cov = sigma2 * (inv @ gram @ inv.T)
    return beta, np.sqrt(np.diag(cov)), n - p


def fit_feature(df, feature, outcome, covariates, penalizer, model="ridge", normal_ci=False):
    """Estimate the association using complete rows for this feature."""
    d = df[[outcome, feature, *covariates]].replace([np.inf, -np.inf], np.nan).dropna()
    if len(d) < MIN_N or len(d) <= len(covariates) + 2:
        return None
    y = d[outcome].to_numpy(dtype=float)
    x = d[feature].to_numpy(dtype=float)
    if model not in ("ridge", "standardized-ridge"):
        raise ValueError(f"Unknown linear model: {model}")
    standardized = model == "standardized-ridge"
    sd = x.std(ddof=1 if standardized else 0)
    if sd == 0 or y.std() == 0:
        return None
    x = (x - x.mean()) / sd
    cov = d[covariates].to_numpy(dtype=float)
    if standardized:
        y = (y - y.mean()) / y.std(ddof=1)
        # Keep binary indicators on their original scale.
        continuous = d[covariates].nunique().to_numpy() > 2
        cov = cov.copy()
        z = cov[:, continuous]
        cov[:, continuous] = (z - z.mean(axis=0)) / z.std(axis=0, ddof=1)
    X = np.column_stack([np.ones(len(d)), x, cov])

    if penalizer == 0:
        # Solve the unpenalized model by QR decomposition.
        q, r = np.linalg.qr(X, mode="reduced")
        if np.linalg.matrix_rank(r) < r.shape[1]:
            warnings.warn(f"{feature} skipped because the design is rank deficient.")
            return None
        beta = np.linalg.solve(r, q.T @ y)
        dof = len(d) - X.shape[1]
        residual = y - X @ beta
        se = np.linalg.norm(np.linalg.inv(r), axis=1) * np.sqrt((residual @ residual) / dof)
    else:
        beta, se, dof = ridge_fit(y, X, penalizer)

    b, s = beta[1], se[1]
    if not np.isfinite(s) or s <= 0:
        return None
    t = b / s
    crit = 1.96 if normal_ci else stats.t.ppf(0.975, dof)
    return {
        "feature": feature,
        "n": len(d),
        "beta": b,
        "se": s,
        "ci_lower": b - crit * s,
        "ci_upper": b + crit * s,
        "t": t,
        "p_value": 2 * stats.t.sf(abs(t), dof),
        "penalizer": penalizer,
    }


def run(df, features, outcome, covariates, penalizer, model="ridge", normal_ci=False):
    if not np.isfinite(penalizer) or penalizer < 0:
        raise ValueError("The penalty must be finite and nonnegative.")
    cols = [outcome, *covariates, *features]
    if len(set(cols)) != len(cols):
        raise ValueError("Outcome, covariate and feature columns must be distinct.")
    rows = []
    for feature in features:
        row = fit_feature(df, feature, outcome, covariates, penalizer, model, normal_ci)
        if row is not None:
            rows.append(row)
    res = pd.DataFrame(rows)
    if res.empty:
        return res
    res["fdr"] = multipletests(res["p_value"], method="fdr_bh")[1]
    with np.errstate(divide="ignore"):
        res["neg_log10_p"] = np.minimum(-np.log10(res["p_value"]), 500)
    return res.sort_values("p_value").reset_index(drop=True)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--input", default=INPUT_FILE)
    ap.add_argument("--output", default=OUTPUT_FILE)
    ap.add_argument("--outcome", default=OUTCOME)
    ap.add_argument("--covariates", nargs="*", default=COVARIATES)
    ap.add_argument("--features", nargs="+", default=FEATURES)
    ap.add_argument("--feature-prefix", default=FEATURE_PREFIX)
    ap.add_argument("--model", choices=["ridge", "standardized-ridge"], default="ridge")
    ap.add_argument("--penalizer", type=float, help="ridge penalty (default 0.01)")
    ap.add_argument("--normal-ci", action="store_true", help="use 1.96 x SE for 95%% limits")
    a = ap.parse_args()

    df = pd.read_csv(a.input)
    features = a.features or [c for c in df.columns if c.startswith(a.feature_prefix)]
    penalty = PENALIZER if a.penalizer is None else a.penalizer
    res = run(df, features, a.outcome, a.covariates, penalty, a.model, a.normal_ci)
    if res.empty:
        ap.error("No valid estimates. Check the feature names, complete cases and covariates.")
    res.to_csv(a.output, index=False)
    print(f"Saved {len(res)} of {len(features)} features to {a.output}")


if __name__ == "__main__":
    main()
