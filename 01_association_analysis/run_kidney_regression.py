#!/usr/bin/env python3
"""
eGFR & UACR Linear Regression Against Omics Features
=====================================================
Model 1: baseline_egfr ~ omics_feature + sex + age + PC1-10 + UACR
Model 2: uacr_mg_g_combined ~ omics_feature + sex + age + PC1-10 + baseline_egfr

For metabolomics: NO smoking in covariates
For proteomics: smoking_status included

Date: 2026-02-22
"""

import pandas as pd
import numpy as np
from scipy import stats
import os, time

# ============================================================================
# PATHS
# ============================================================================
BASE_DL = "/path/to/data/ukb_downloads"
BASE_AN = "/path/to/data/ukb_analysis"
EXPORTS = os.path.join(BASE_DL, "extracted_parquet", "exports")
OUT_DIR = os.path.join(BASE_AN, "kidney_regression_results")
os.makedirs(OUT_DIR, exist_ok=True)

# ============================================================================
# HELPER FUNCTIONS
# ============================================================================

def compute_neg_log10_p(p_value):
    """Compute -log10(p) handling very small p-values."""
    if p_value <= 0 or np.isnan(p_value):
        return 300.0
    try:
        return -np.log10(p_value)
    except:
        return 300.0


def run_linear_ridge_regression(df, outcome_col, omics_cols, covariates, penalizer=0.01):
    """Run ridge-penalized linear regression for each omics feature."""
    results = []
    available_covs = [c for c in covariates if c in df.columns]
    total = len(omics_cols)

    for i, feature in enumerate(omics_cols):
        if (i + 1) % 500 == 0 or (i + 1) == total:
            print(f"    [{i+1}/{total}] {feature}")
        try:
            cols_needed = [outcome_col, feature] + available_covs
            df_sub = df[cols_needed].dropna()

            if len(df_sub) < 100:
                continue

            y = df_sub[outcome_col].values
            X_feature = df_sub[feature].values.reshape(-1, 1)

            # Standardize feature
            feat_std = X_feature.std()
            if feat_std == 0:
                continue
            X_std = (X_feature - X_feature.mean()) / feat_std

            # Covariates
            X_covs = df_sub[available_covs].values
            X = np.hstack([np.ones((X_std.shape[0], 1)), X_std, X_covs])

            n = len(y)
            p = X.shape[1]

            # Ridge regression
            XtX = X.T @ X
            XtX_reg = XtX + penalizer * np.eye(p)
            beta = np.linalg.solve(XtX_reg, X.T @ y)

            # Standard errors
            y_pred = X @ beta
            residuals = y - y_pred
            sigma2 = np.sum(residuals**2) / (n - p)
            try:
                cov_beta = sigma2 * np.linalg.inv(XtX_reg @ np.linalg.inv(XtX) @ XtX_reg)
            except:
                cov_beta = sigma2 * np.linalg.inv(XtX_reg)

            se = np.sqrt(np.diag(cov_beta))

            # Feature coefficient at index 1 (after intercept)
            beta_feature = beta[1]
            se_feature = se[1]
            t_stat = beta_feature / se_feature
            p_value = 2 * (1 - stats.t.cdf(abs(t_stat), n - p))
            neg_log10_p = compute_neg_log10_p(p_value)

            # R-squared
            ss_res = np.sum(residuals**2)
            ss_tot = np.sum((y - y.mean())**2)
            r_squared = 1 - ss_res / ss_tot

            results.append({
                'feature': feature,
                'n_samples': n,
                'beta': beta_feature,
                'se': se_feature,
                'p_value': p_value,
                't': t_stat,
                'r_squared': r_squared,
                'neg_log10_p': neg_log10_p,
                'converged': True,
                'error': ''
            })

        except Exception as e:
            results.append({
                'feature': feature,
                'n_samples': 0,
                'beta': np.nan,
                'se': np.nan,
                'p_value': np.nan,
                't': np.nan,
                'r_squared': np.nan,
                'neg_log10_p': np.nan,
                'converged': False,
                'error': str(e)
            })

    df_results = pd.DataFrame(results)

    # FDR correction
    if len(df_results) > 0 and df_results['p_value'].notna().any():
        try:
            p_vals = df_results['p_value'].fillna(1).values
            n_tests = len(p_vals)
            sorted_idx = np.argsort(p_vals)
            ranks = np.empty(n_tests, dtype=int)
            ranks[sorted_idx] = np.arange(1, n_tests + 1)
            fdr_q = p_vals * n_tests / ranks
            fdr_q = np.minimum.accumulate(fdr_q[np.argsort(-p_vals)])[np.argsort(np.argsort(-p_vals))]
            fdr_q = np.minimum(fdr_q, 1.0)
            df_results['fdr_q'] = fdr_q
        except Exception as e:
            print(f"    Warning: Could not compute FDR: {e}")
            df_results['fdr_q'] = np.nan
    else:
        df_results['fdr_q'] = np.nan

    return df_results


# ============================================================================
# LOAD DATA
# ============================================================================

print("=" * 70)
print("eGFR & UACR REGRESSION ANALYSES")
print("=" * 70)

print("\n[1] Loading covariates...")
demo = pd.read_csv(os.path.join(EXPORTS, "ukb_base_demographics.csv"),
                    usecols=['eid', 'age_at_baseline', 'sex', 'smoking_status'])
pcs = pd.read_csv(os.path.join(EXPORTS, "ukb_genetic_pcs.csv"))
pc_cols = [f'pc{i}' for i in range(1, 11)]
print(f"    Demographics: {len(demo)}")
print(f"    PCs: {len(pcs)}")

print("[2] Loading eGFR...")
egfr = pd.read_csv(os.path.join(EXPORTS, "ukb_egfr_slope.csv"),
                    usecols=['eid', 'baseline_egfr'])
print(f"    eGFR records: {len(egfr)}")

print("[3] Loading UACR...")
uacr = pd.read_csv(os.path.join(EXPORTS, "ukb_uacr.csv"),
                    usecols=['eid', 'uacr_mg_g_combined'])
print(f"    UACR records: {len(uacr)}")

# Merge covariates
cov_df = demo.merge(pcs, on='eid', how='inner')
cov_df = cov_df.merge(egfr, on='eid', how='inner')
cov_df = cov_df.merge(uacr, on='eid', how='inner')
print(f"    Merged covariates: {len(cov_df)}")

# ============================================================================
# METABOLOMICS
# ============================================================================

print("\n[4] Loading metabolomics...")
met = pd.read_csv(os.path.join(BASE_DL, "nmr_biomarkers_qc_325.csv"))
met = met[met['visit_index'] == 0].drop(columns=['visit_index', 'qc_corrected'], errors='ignore')
print(f"    Metabolomics baseline: {len(met)}")

met_df = met.merge(cov_df, on='eid', how='inner')
print(f"    Merged with covariates: {len(met_df)}")

met_features = [c for c in met.columns if c != 'eid']
print(f"    Metabolite features: {len(met_features)}")

# --- Metabolomics covariates (NO smoking) ---
met_covs_egfr = ['sex', 'age_at_baseline', 'uacr_mg_g_combined'] + pc_cols
met_covs_uacr = ['sex', 'age_at_baseline', 'baseline_egfr'] + pc_cols

print(f"\n    eGFR covariates (met): {met_covs_egfr}")
print(f"    UACR covariates (met): {met_covs_uacr}")

# --- Run metabolomics eGFR ---
print("\n" + "=" * 70)
print("MODEL 1A: baseline_egfr ~ metabolite + sex + age + PCs + UACR (metabolomics)")
print("=" * 70)
t0 = time.time()
res_met_egfr = run_linear_ridge_regression(met_df, 'baseline_egfr', met_features, met_covs_egfr)
res_met_egfr['outcome'] = 'eGFR'
res_met_egfr['platform'] = 'metabolomics'
out_path = os.path.join(OUT_DIR, "egfr_metabolomics_results.csv")
res_met_egfr.sort_values('p_value').to_csv(out_path, index=False)
n_sig = (res_met_egfr['fdr_q'] < 0.05).sum()
print(f"    Done in {time.time()-t0:.1f}s | N sig (FDR<0.05): {n_sig}/{len(res_met_egfr)}")
print(f"    Saved: {out_path}")

# --- Run metabolomics UACR ---
print("\n" + "=" * 70)
print("MODEL 2A: UACR ~ metabolite + sex + age + PCs + baseline_egfr (metabolomics)")
print("=" * 70)
t0 = time.time()
res_met_uacr = run_linear_ridge_regression(met_df, 'uacr_mg_g_combined', met_features, met_covs_uacr)
res_met_uacr['outcome'] = 'UACR'
res_met_uacr['platform'] = 'metabolomics'
out_path = os.path.join(OUT_DIR, "uacr_metabolomics_results.csv")
res_met_uacr.sort_values('p_value').to_csv(out_path, index=False)
n_sig = (res_met_uacr['fdr_q'] < 0.05).sum()
print(f"    Done in {time.time()-t0:.1f}s | N sig (FDR<0.05): {n_sig}/{len(res_met_uacr)}")
print(f"    Saved: {out_path}")

# Free metabolomics
del met, met_df
import gc; gc.collect()

# ============================================================================
# PROTEOMICS
# ============================================================================

print("\n[5] Loading proteomics...")
prot = pd.read_csv(os.path.join(BASE_DL, "olink_proteomics_qc_2920.csv"))
print(f"    Proteomics: {len(prot)}")

prot_df = prot.merge(cov_df, on='eid', how='inner')
print(f"    Merged with covariates: {len(prot_df)}")

prot_features = [c for c in prot.columns if c != 'eid']
print(f"    Protein features: {len(prot_features)}")

# --- Proteomics covariates (WITH smoking) ---
prot_covs_egfr = ['sex', 'age_at_baseline', 'smoking_status', 'uacr_mg_g_combined'] + pc_cols
prot_covs_uacr = ['sex', 'age_at_baseline', 'smoking_status', 'baseline_egfr'] + pc_cols

print(f"\n    eGFR covariates (prot): {prot_covs_egfr}")
print(f"    UACR covariates (prot): {prot_covs_uacr}")

# --- Run proteomics eGFR ---
print("\n" + "=" * 70)
print("MODEL 1B: baseline_egfr ~ protein + sex + age + smoking + PCs + UACR (proteomics)")
print("=" * 70)
t0 = time.time()
res_prot_egfr = run_linear_ridge_regression(prot_df, 'baseline_egfr', prot_features, prot_covs_egfr)
res_prot_egfr['outcome'] = 'eGFR'
res_prot_egfr['platform'] = 'proteomics'
out_path = os.path.join(OUT_DIR, "egfr_proteomics_results.csv")
res_prot_egfr.sort_values('p_value').to_csv(out_path, index=False)
n_sig = (res_prot_egfr['fdr_q'] < 0.05).sum()
print(f"    Done in {time.time()-t0:.1f}s | N sig (FDR<0.05): {n_sig}/{len(res_prot_egfr)}")
print(f"    Saved: {out_path}")

# --- Run proteomics UACR ---
print("\n" + "=" * 70)
print("MODEL 2B: UACR ~ protein + sex + age + smoking + PCs + baseline_egfr (proteomics)")
print("=" * 70)
t0 = time.time()
res_prot_uacr = run_linear_ridge_regression(prot_df, 'uacr_mg_g_combined', prot_features, prot_covs_uacr)
res_prot_uacr['outcome'] = 'UACR'
res_prot_uacr['platform'] = 'proteomics'
out_path = os.path.join(OUT_DIR, "uacr_proteomics_results.csv")
res_prot_uacr.sort_values('p_value').to_csv(out_path, index=False)
n_sig = (res_prot_uacr['fdr_q'] < 0.05).sum()
print(f"    Done in {time.time()-t0:.1f}s | N sig (FDR<0.05): {n_sig}/{len(res_prot_uacr)}")
print(f"    Saved: {out_path}")

# ============================================================================
# COMBINED SUMMARY
# ============================================================================

print("\n" + "=" * 70)
print("SUMMARY")
print("=" * 70)

all_results = pd.concat([res_met_egfr, res_met_uacr, res_prot_egfr, res_prot_uacr], ignore_index=True)
all_results.sort_values('p_value').to_csv(os.path.join(OUT_DIR, "all_kidney_regression_results.csv"), index=False)

for outcome in ['eGFR', 'UACR']:
    for platform in ['metabolomics', 'proteomics']:
        sub = all_results[(all_results['outcome'] == outcome) & (all_results['platform'] == platform)]
        n_sig = (sub['fdr_q'] < 0.05).sum()
        n_total = len(sub)
        top = sub.sort_values('p_value').head(3)
        print(f"\n  {outcome} ~ {platform}: {n_sig}/{n_total} sig (FDR<0.05)")
        for _, row in top.iterrows():
            print(f"    {row['feature']:30s}  β={row['beta']:+.4f}  p={row['p_value']:.2e}  FDR={row['fdr_q']:.2e}")

print(f"\nAll results saved to: {OUT_DIR}")
print("=" * 70)
