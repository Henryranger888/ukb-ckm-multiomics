#!/usr/bin/env python3
"""
Medication-Adjusted Regression Analyses
========================================
1. LDL: Divide by 0.7 for lipid-lowering drug users (to reverse statin effect)
2. SBP: Add 15 for BP-lowering drug users  
3. DBP: Add 10 for BP-lowering drug users
4. T2DM: Penalized Cox regression (penalizer=0.01)

Uses winsorized omics data and records actual -log10(p) even if > 300
"""

import pandas as pd
import numpy as np
from scipy import stats
import warnings
import os
from pathlib import Path

warnings.filterwarnings('ignore')

# Paths
ANALYSIS_DIR = "/path/to/data/ukb_analysis/analysis_data_winsorized"
OUTPUT_DIR = "/path/to/data/ukb_analysis/ridge_results"

# Covariates for linear models
COVARIATES = ['sex', 'age_at_baseline', 'smoking_status', 
              'pc1', 'pc2', 'pc3', 'pc4', 'pc5', 'pc6', 'pc7', 'pc8', 'pc9', 'pc10']

# Covariates for Cox models (CAD, T2DM)
COX_COVARIATES = ['sex', 'age_at_baseline', 'smoking_status',
                  'pc1', 'pc2', 'pc3', 'pc4', 'pc5', 'pc6', 'pc7', 'pc8', 'pc9', 'pc10']

# Covariates for Kidney Cox models (KFRE: age, sex, eGFR, UACR)
KIDNEY_COVARIATES = ['sex', 'age_at_baseline', 'smoking_status',
                     'baseline_egfr', 'uacr_mg_g_combined',
                     'pc1', 'pc2', 'pc3', 'pc4', 'pc5', 'pc6', 'pc7', 'pc8', 'pc9', 'pc10']

print("=" * 70)
print("MEDICATION-ADJUSTED REGRESSION ANALYSES")
print("=" * 70)


def get_omics_features(df):
    """Extract omics feature columns from dataframe."""
    # Non-omics columns to exclude
    non_omics = ['eid', 'visit_index', 'rn', 'baseline_date', 'outcome',
                 'ldl_baseline', 'sbp_baseline', 'dbp_baseline', 
                 'baseline_lipid_lowering_drug', 'baseline_bp_lowering_drug',
                 'lipid_lowering_drug_i1', 'lipid_lowering_drug_i2', 'lipid_lowering_drug_i3',
                 'bp_lowering_drug_i1', 'bp_lowering_drug_i2', 'bp_lowering_drug_i3',
                 't2dm_event', 't2dm_time', 'max_followup_years', 'is_deceased',
                 'time', 'event', 'incident_t2dm', 'follow_up_years', 'censor_date',
                 'sex', 'age_at_baseline', 'smoking_status',
                 'baseline_egfr', 'uacr_mg_g_combined', 'kidney_event', 'kidney_time',
                 'egfr_baseline_slope', 'egfr_slope_per_year',
                 'pc1', 'pc2', 'pc3', 'pc4', 'pc5', 'pc6', 'pc7', 'pc8', 'pc9', 'pc10']
    
    omics_cols = [c for c in df.columns if c not in non_omics]
    return omics_cols


def compute_neg_log10_p(p_value):
    """Compute -log10(p) handling very small p-values."""
    if p_value == 0:
        # Return a large value for p=0 (machine precision limit)
        return 500  # Effectively infinite significance
    elif p_value < 1e-300:
        # Use log10 directly for extremely small p-values
        try:
            return -np.log10(p_value)
        except:
            return 300
    else:
        return -np.log10(p_value)


def run_linear_ridge_regression(df, outcome_col, omics_cols, covariates, penalizer=0.01):
    """Run ridge-penalized linear regression for each omics feature."""
    from sklearn.linear_model import Ridge
    
    results = []
    
    # Prepare covariate data
    available_covs = [c for c in covariates if c in df.columns]
    
    for feature in omics_cols:
        try:
            # Get complete cases
            cols_needed = [outcome_col, feature] + available_covs
            df_sub = df[cols_needed].dropna()
            
            if len(df_sub) < 100:
                continue
            
            # Prepare X and y
            y = df_sub[outcome_col].values
            X_feature = df_sub[feature].values.reshape(-1, 1)
            
            # Standardize feature for comparable coefficients
            X_std = (X_feature - X_feature.mean()) / X_feature.std()
            
            # Add covariates
            X_covs = df_sub[available_covs].values
            X = np.hstack([X_std, X_covs])
            
            # Add intercept
            X = np.hstack([np.ones((X.shape[0], 1)), X])
            
            # Fit OLS for interpretable p-values (ridge for stability)
            # Using OLS here since we want p-values
            n = len(y)
            p = X.shape[1]
            
            # OLS solution with ridge regularization on feature coefficient
            XtX = X.T @ X
            XtX_reg = XtX + penalizer * np.eye(p)
            beta = np.linalg.solve(XtX_reg, X.T @ y)
            
            # Calculate residuals and standard errors
            y_pred = X @ beta
            residuals = y - y_pred
            sigma2 = np.sum(residuals**2) / (n - p)
            
            # Covariance matrix of beta
            try:
                cov_beta = sigma2 * np.linalg.inv(XtX_reg @ np.linalg.inv(XtX) @ XtX_reg)
            except:
                cov_beta = sigma2 * np.linalg.inv(XtX_reg)
            
            se = np.sqrt(np.diag(cov_beta))
            
            # Feature coefficient is at index 1 (after intercept)
            beta_feature = beta[1]
            se_feature = se[1]
            
            # t-statistic and p-value
            t_stat = beta_feature / se_feature
            p_value = 2 * (1 - stats.t.cdf(abs(t_stat), n - p))
            
            # Compute -log10(p) with handling for very small values
            neg_log10_p = compute_neg_log10_p(p_value)
            
            results.append({
                'feature': feature,
                'n_samples': n,
                'beta': beta_feature,
                'se': se_feature,
                'p_value': p_value,
                'converged': True,
                't': t_stat,
                'error': '',
                'fdr_q': np.nan,  # Will compute later
                'neg_log10_p': neg_log10_p
            })
            
        except Exception as e:
            results.append({
                'feature': feature,
                'n_samples': 0,
                'beta': np.nan,
                'se': np.nan,
                'p_value': np.nan,
                'converged': False,
                't': np.nan,
                'error': str(e),
                'fdr_q': np.nan,
                'neg_log10_p': np.nan
            })
    
    # Create results dataframe
    df_results = pd.DataFrame(results)
    
    # Compute FDR q-values using Benjamini-Hochberg method
    if len(df_results) > 0 and df_results['p_value'].notna().any():
        try:
            p_vals = df_results['p_value'].fillna(1).values
            n = len(p_vals)
            sorted_idx = np.argsort(p_vals)
            ranks = np.empty(n, dtype=int)
            ranks[sorted_idx] = np.arange(1, n + 1)
            fdr_q = p_vals * n / ranks
            fdr_q = np.minimum.accumulate(fdr_q[np.argsort(-p_vals)])[np.argsort(np.argsort(-p_vals))]
            fdr_q = np.minimum(fdr_q, 1.0)
            df_results['fdr_q'] = fdr_q
        except Exception as e:
            print(f"    Warning: Could not compute FDR: {e}")
    
    return df_results


def run_cox_regression(df, time_col, event_col, omics_cols, covariates, penalizer=0.01):
    """Run penalized Cox regression for each omics feature."""
    from lifelines import CoxPHFitter
    
    results = []
    
    # Prepare covariate data
    available_covs = [c for c in covariates if c in df.columns]
    
    for i, feature in enumerate(omics_cols):
        if (i + 1) % 100 == 0:
            print(f"    Processing feature {i+1}/{len(omics_cols)}: {feature}")
        
        try:
            # Get complete cases
            cols_needed = [time_col, event_col, feature] + available_covs
            df_sub = df[cols_needed].dropna()
            
            # Filter positive time
            df_sub = df_sub[df_sub[time_col] > 0]
            
            if len(df_sub) < 100:
                continue
            
            # Standardize feature
            feature_std = (df_sub[feature] - df_sub[feature].mean()) / df_sub[feature].std()
            df_sub = df_sub.copy()
            df_sub['feature_std'] = feature_std
            
            # Prepare data for Cox
            cox_cols = [time_col, event_col, 'feature_std'] + available_covs
            df_cox = df_sub[cox_cols].copy()
            
            # Fit Cox model
            cph = CoxPHFitter(penalizer=penalizer)
            cph.fit(df_cox, duration_col=time_col, event_col=event_col)
            
            # Get results for the feature
            summary = cph.summary
            
            if 'feature_std' in summary.index:
                row = summary.loc['feature_std']
                coef = row['coef']
                se = row['se(coef)']
                hr = row['exp(coef)']
                p_value = row['p']
                z = row['z']
                
                # Compute -log10(p) with handling for very small values
                neg_log10_p = compute_neg_log10_p(p_value)
                
                results.append({
                    'feature': feature,
                    'n_samples': len(df_cox),
                    'n_events': int(df_cox[event_col].sum()),
                    'coef': coef,
                    'se': se,
                    'hr': hr,
                    'hr_lower_95': row['exp(coef) lower 95%'],
                    'hr_upper_95': row['exp(coef) upper 95%'],
                    'z': z,
                    'p_value': p_value,
                    'converged': True,
                    'error': '',
                    'fdr_q': np.nan,
                    'neg_log10_p': neg_log10_p
                })
            
        except Exception as e:
            results.append({
                'feature': feature,
                'n_samples': 0,
                'n_events': 0,
                'coef': np.nan,
                'se': np.nan,
                'hr': np.nan,
                'hr_lower_95': np.nan,
                'hr_upper_95': np.nan,
                'z': np.nan,
                'p_value': np.nan,
                'converged': False,
                'error': str(e),
                'fdr_q': np.nan,
                'neg_log10_p': np.nan
            })
    
    # Create results dataframe
    df_results = pd.DataFrame(results)
    
    # Compute FDR q-values
    if len(df_results) > 0 and df_results['p_value'].notna().any():
        try:
            p_vals = df_results['p_value'].fillna(1).values
            n = len(p_vals)
            sorted_idx = np.argsort(p_vals)
            ranks = np.empty(n, dtype=int)
            ranks[sorted_idx] = np.arange(1, n + 1)
            fdr_q = p_vals * n / ranks
            fdr_q = np.minimum.accumulate(fdr_q[np.argsort(-p_vals)])[np.argsort(np.argsort(-p_vals))]
            fdr_q = np.minimum(fdr_q, 1.0)
            df_results['fdr_q'] = fdr_q
        except Exception as e:
            print(f"    Warning: Could not compute FDR: {e}")
    
    return df_results


# ============================================================================
# LDL ANALYSIS - Divide by 0.7 for lipid-lowering drug users
# ============================================================================

def run_ldl_analysis(omics_type):
    """Run LDL analysis with medication adjustment."""
    print(f"\n{'='*70}")
    print(f"LDL ANALYSIS ({omics_type})")
    print(f"{'='*70}")
    
    # Load data
    file_path = f"{ANALYSIS_DIR}/{omics_type}/ldl_lm_{omics_type}.csv"
    df = pd.read_csv(file_path)
    print(f"Loaded {len(df):,} rows")
    
    # Check for medication column
    if 'baseline_lipid_lowering_drug' not in df.columns:
        print("ERROR: baseline_lipid_lowering_drug column not found!")
        return None
    
    # Apply medication adjustment: LDL / 0.7 for drug users
    n_drug = df['baseline_lipid_lowering_drug'].sum()
    print(f"Lipid-lowering drug users: {n_drug:,} ({n_drug/len(df)*100:.1f}%)")
    
    # Create adjusted LDL
    df['ldl_adjusted'] = df['outcome'].copy()  # outcome is the LDL value
    mask = df['baseline_lipid_lowering_drug'] == 1
    df.loc[mask, 'ldl_adjusted'] = df.loc[mask, 'outcome'] / 0.7
    
    print(f"LDL before adjustment - mean: {df['outcome'].mean():.2f}, std: {df['outcome'].std():.2f}")
    print(f"LDL after adjustment  - mean: {df['ldl_adjusted'].mean():.2f}, std: {df['ldl_adjusted'].std():.2f}")
    
    # Get omics features
    omics_cols = get_omics_features(df)
    print(f"Omics features: {len(omics_cols)}")
    
    # Run regression
    print("Running ridge regression...")
    results = run_linear_ridge_regression(df, 'ldl_adjusted', omics_cols, COVARIATES)
    
    # Save results
    output_file = f"{OUTPUT_DIR}/ldl_adjusted_lm_{omics_type}_results.csv"
    results.to_csv(output_file, index=False)
    print(f"Saved: {output_file}")
    print(f"  Significant (FDR < 0.05): {(results['fdr_q'] < 0.05).sum()}")
    
    return results


# ============================================================================
# SBP ANALYSIS - Add 15 for BP-lowering drug users
# ============================================================================

def run_sbp_analysis(omics_type):
    """Run SBP analysis with medication adjustment."""
    print(f"\n{'='*70}")
    print(f"SBP ANALYSIS ({omics_type})")
    print(f"{'='*70}")
    
    # Load data
    file_path = f"{ANALYSIS_DIR}/{omics_type}/sbp_lm_{omics_type}.csv"
    df = pd.read_csv(file_path)
    print(f"Loaded {len(df):,} rows")
    
    # Check for medication column
    if 'baseline_bp_lowering_drug' not in df.columns:
        print("ERROR: baseline_bp_lowering_drug column not found!")
        return None
    
    # Apply medication adjustment: SBP + 15 for drug users
    n_drug = df['baseline_bp_lowering_drug'].sum()
    print(f"BP-lowering drug users: {n_drug:,} ({n_drug/len(df)*100:.1f}%)")
    
    # Create adjusted SBP
    df['sbp_adjusted'] = df['outcome'].copy()
    mask = df['baseline_bp_lowering_drug'] == 1
    df.loc[mask, 'sbp_adjusted'] = df.loc[mask, 'outcome'] + 15
    
    print(f"SBP before adjustment - mean: {df['outcome'].mean():.1f}, std: {df['outcome'].std():.1f}")
    print(f"SBP after adjustment  - mean: {df['sbp_adjusted'].mean():.1f}, std: {df['sbp_adjusted'].std():.1f}")
    
    # Get omics features
    omics_cols = get_omics_features(df)
    print(f"Omics features: {len(omics_cols)}")
    
    # Run regression
    print("Running ridge regression...")
    results = run_linear_ridge_regression(df, 'sbp_adjusted', omics_cols, COVARIATES)
    
    # Save results
    output_file = f"{OUTPUT_DIR}/sbp_adjusted_lm_{omics_type}_results.csv"
    results.to_csv(output_file, index=False)
    print(f"Saved: {output_file}")
    print(f"  Significant (FDR < 0.05): {(results['fdr_q'] < 0.05).sum()}")
    
    return results


# ============================================================================
# DBP ANALYSIS - Add 10 for BP-lowering drug users
# ============================================================================

def run_dbp_analysis(omics_type):
    """Run DBP analysis with medication adjustment."""
    print(f"\n{'='*70}")
    print(f"DBP ANALYSIS ({omics_type})")
    print(f"{'='*70}")
    
    # Load data
    file_path = f"{ANALYSIS_DIR}/{omics_type}/dbp_lm_{omics_type}.csv"
    df = pd.read_csv(file_path)
    print(f"Loaded {len(df):,} rows")
    
    # Check for medication column
    if 'baseline_bp_lowering_drug' not in df.columns:
        print("ERROR: baseline_bp_lowering_drug column not found!")
        return None
    
    # Apply medication adjustment: DBP + 10 for drug users
    n_drug = df['baseline_bp_lowering_drug'].sum()
    print(f"BP-lowering drug users: {n_drug:,} ({n_drug/len(df)*100:.1f}%)")
    
    # Create adjusted DBP
    df['dbp_adjusted'] = df['outcome'].copy()
    mask = df['baseline_bp_lowering_drug'] == 1
    df.loc[mask, 'dbp_adjusted'] = df.loc[mask, 'outcome'] + 10
    
    print(f"DBP before adjustment - mean: {df['outcome'].mean():.1f}, std: {df['outcome'].std():.1f}")
    print(f"DBP after adjustment  - mean: {df['dbp_adjusted'].mean():.1f}, std: {df['dbp_adjusted'].std():.1f}")
    
    # Get omics features
    omics_cols = get_omics_features(df)
    print(f"Omics features: {len(omics_cols)}")
    
    # Run regression
    print("Running ridge regression...")
    results = run_linear_ridge_regression(df, 'dbp_adjusted', omics_cols, COVARIATES)
    
    # Save results
    output_file = f"{OUTPUT_DIR}/dbp_adjusted_lm_{omics_type}_results.csv"
    results.to_csv(output_file, index=False)
    print(f"Saved: {output_file}")
    print(f"  Significant (FDR < 0.05): {(results['fdr_q'] < 0.05).sum()}")
    
    return results


# ============================================================================
# T2DM ANALYSIS - Penalized Cox regression
# ============================================================================

def run_t2dm_analysis(omics_type):
    """Run T2DM Cox regression analysis."""
    print(f"\n{'='*70}")
    print(f"T2DM COX ANALYSIS ({omics_type})")
    print(f"{'='*70}")
    
    # Load data
    file_path = f"{ANALYSIS_DIR}/{omics_type}/t2dm_cox_{omics_type}.csv"
    df = pd.read_csv(file_path)
    print(f"Loaded {len(df):,} rows")
    print(f"Incident T2DM events: {df['event'].sum():,} ({df['event'].mean()*100:.1f}%)")
    print(f"Mean follow-up: {df['time'].mean():.2f} years")
    
    # Get omics features
    omics_cols = get_omics_features(df)
    print(f"Omics features: {len(omics_cols)}")
    
    # Run Cox regression
    print("Running penalized Cox regression (penalizer=0.01)...")
    results = run_cox_regression(df, 'time', 'event', omics_cols, COX_COVARIATES, penalizer=0.01)
    
    # Save results
    output_file = f"{OUTPUT_DIR}/t2dm_cox_{omics_type}_results.csv"
    results.to_csv(output_file, index=False)
    print(f"Saved: {output_file}")
    print(f"  Significant (FDR < 0.05): {(results['fdr_q'] < 0.05).sum()}")
    
    return results


# ============================================================================
# CAD ANALYSIS - Penalized Cox regression
# ============================================================================

def run_cad_analysis(omics_type):
    """Run CAD Cox regression analysis."""
    print(f"\n{'='*70}")
    print(f"CAD COX ANALYSIS ({omics_type})")
    print(f"{'='*70}")
    
    # Load data
    file_path = f"{ANALYSIS_DIR}/{omics_type}/cad_cox_{omics_type}.csv"
    df = pd.read_csv(file_path)
    print(f"Loaded {len(df):,} rows")
    print(f"Incident CAD events: {df['event'].sum():,} ({df['event'].mean()*100:.1f}%)")
    print(f"Mean follow-up: {df['time'].mean():.2f} years")
    
    # Get omics features
    omics_cols = get_omics_features(df)
    print(f"Omics features: {len(omics_cols)}")
    
    # Run Cox regression with smoking
    print("Running penalized Cox regression (penalizer=0.01)...")
    results = run_cox_regression(df, 'time', 'event', omics_cols, COX_COVARIATES, penalizer=0.01)
    
    # Save results
    output_file = f"{OUTPUT_DIR}/cad_cox_{omics_type}_results.csv"
    results.to_csv(output_file, index=False)
    print(f"Saved: {output_file}")
    print(f"  Significant (FDR < 0.05): {(results['fdr_q'] < 0.05).sum()}")
    
    return results


# ============================================================================
# KIDNEY ANALYSIS - Penalized Cox regression with KFRE covariates
# ============================================================================

def run_kidney_analysis(omics_type):
    """Run Kidney Cox regression analysis with KFRE covariates."""
    print(f"\n{'='*70}")
    print(f"KIDNEY COX ANALYSIS ({omics_type}) - KFRE adjusted")
    print(f"{'='*70}")
    
    # Load data
    file_path = f"{ANALYSIS_DIR}/{omics_type}/kidney_cox_{omics_type}.csv"
    df = pd.read_csv(file_path)
    print(f"Loaded {len(df):,} rows")
    print(f"Incident kidney events: {df['event'].sum():,} ({df['event'].mean()*100:.1f}%)")
    print(f"Mean follow-up: {df['time'].mean():.2f} years")
    
    # Get omics features
    omics_cols = get_omics_features(df)
    print(f"Omics features: {len(omics_cols)}")
    
    # Run Cox regression with KFRE covariates
    print("Running penalized Cox regression with KFRE covariates (penalizer=0.01)...")
    print(f"KFRE covariates: {KIDNEY_COVARIATES}")
    results = run_cox_regression(df, 'time', 'event', omics_cols, KIDNEY_COVARIATES, penalizer=0.01)
    
    # Save results
    output_file = f"{OUTPUT_DIR}/kidney_cox_{omics_type}_results.csv"
    results.to_csv(output_file, index=False)
    print(f"Saved: {output_file}")
    print(f"  Significant (FDR < 0.05): {(results['fdr_q'] < 0.05).sum()}")
    
    return results


# ============================================================================
# RUN ALL ANALYSES
# ============================================================================

if __name__ == "__main__":
    import time
    
    start_time = time.time()
    
    # =====================================================
    # ONLY RUN ANALYSES WITH CORRECTED COVARIATES
    # (LDL, SBP, DBP already have correct covariates)
    # =====================================================
    
    # CAD analyses (now includes smoking_status)
    print("\n" + "="*70)
    print("Running CAD Cox with corrected covariates (+ smoking_status)")
    print("="*70)
    cad_met = run_cad_analysis('metabolomics')
    cad_prot = run_cad_analysis('proteomics')
    
    # T2DM analyses (now includes smoking_status)
    print("\n" + "="*70)
    print("Running T2DM Cox with corrected covariates (+ smoking_status)")
    print("="*70)
    t2dm_met = run_t2dm_analysis('metabolomics')
    t2dm_prot = run_t2dm_analysis('proteomics')
    
    # Kidney analyses (now includes smoking_status + KFRE: baseline_egfr, UACR)
    print("\n" + "="*70)
    print("Running Kidney Cox with KFRE covariates (+ smoking, eGFR, UACR)")
    print("="*70)
    kidney_met = run_kidney_analysis('metabolomics')
    kidney_prot = run_kidney_analysis('proteomics')
    
    elapsed = time.time() - start_time
    print(f"\n{'='*70}")
    print(f"ALL COX ANALYSES COMPLETE")
    print(f"{'='*70}")
    print(f"Total time: {elapsed/60:.1f} minutes")
    
    # Summary
    print("\n--- SUMMARY ---")
    all_results = {
        'CAD metabolomics': cad_met,
        'CAD proteomics': cad_prot,
        'T2DM metabolomics': t2dm_met,
        'T2DM proteomics': t2dm_prot,
        'Kidney metabolomics': kidney_met,
        'Kidney proteomics': kidney_prot
    }
    
    for name, results in all_results.items():
        if results is not None:
            n_sig = (results['fdr_q'] < 0.05).sum()
            n_total = len(results)
            print(f"  {name}: {n_sig}/{n_total} significant (FDR < 0.05)")

