#!/usr/bin/env python3
"""
Sensitivity Analysis: Kidney Cox restricted to participants WITHOUT baseline CKD
================================================================================
Same as original Kidney Cox regression (run_phase3_with_pcs.py / run_adjusted_analyses.py)
but restricted to participants with:
  - eGFR >= 60 mL/min/1.73 m²  (no reduced kidney function)
  - UACR < 30 mg/g              (no albuminuria)

This excludes participants with baseline CKD, testing whether
protein-kidney event associations hold even in a "healthy kidney" population.

Covariates remain the same as original kidney Cox:
  Proteomics:   sex, age_at_baseline, smoking_status, PC1-10, baseline_egfr, uacr_mg_g_combined
  Metabolomics: sex, age_at_baseline, PC1-10, baseline_egfr, uacr_mg_g_combined (no smoking)

Runs for both metabolomics and proteomics.
"""

import pandas as pd
import numpy as np
from scipy import stats
from lifelines import CoxPHFitter
import warnings
import time
from pathlib import Path

warnings.filterwarnings('ignore')

# Paths
ANALYSIS_DIR = Path("/path/to/data/ukb_analysis/analysis_data_winsorized")
OUTPUT_DIR = Path("/path/to/data/ukb_analysis/ridge_results")

# Covariates (same as original kidney Cox)
BASE_COVARIATES = ['sex', 'age_at_baseline',
                   'pc1', 'pc2', 'pc3', 'pc4', 'pc5', 'pc6', 'pc7', 'pc8', 'pc9', 'pc10']

RENAL_EXTRA_COX = ['baseline_egfr', 'uacr_mg_g_combined']

# CKD exclusion thresholds
EGFR_THRESHOLD = 60      # mL/min/1.73 m²
UACR_THRESHOLD = 30      # mg/g


def get_omics_features(df):
    """Extract omics feature columns from dataframe."""
    non_omics = ['eid', 'visit_index', 'rn', 'baseline_date', 'outcome',
                 'ldl_baseline', 'sbp_baseline', 'dbp_baseline', 
                 'baseline_lipid_lowering_drug', 'baseline_bp_lowering_drug',
                 't2dm_event', 't2dm_time', 'max_followup_years', 'is_deceased',
                 'time', 'event', 'incident_t2dm', 'follow_up_years', 'censor_date',
                 'sex', 'age_at_baseline', 'smoking_status',
                 'baseline_egfr', 'uacr_mg_g_combined', 'kidney_event', 'kidney_time',
                 'egfr_baseline_slope', 'egfr_slope_per_year',
                 'pc1', 'pc2', 'pc3', 'pc4', 'pc5', 'pc6', 'pc7', 'pc8', 'pc9', 'pc10']
    return [c for c in df.columns if c not in non_omics]


def compute_neg_log10_p(p_value):
    """Compute -log10(p) handling very small p-values."""
    if p_value == 0:
        return 500
    elif p_value < 1e-300:
        try:
            return -np.log10(p_value)
        except:
            return 300
    else:
        return -np.log10(p_value)


def run_cox_regression(df, time_col, event_col, omics_cols, covariates, penalizer=0.01):
    """Run penalized Cox regression for each omics feature."""
    results = []
    available_covs = [c for c in covariates if c in df.columns]
    
    for i, feature in enumerate(omics_cols):
        if (i + 1) % 100 == 0:
            print(f"    Processing feature {i+1}/{len(omics_cols)}: {feature}")
        
        try:
            cols_needed = [time_col, event_col, feature] + available_covs
            df_sub = df[cols_needed].dropna()
            df_sub = df_sub[df_sub[time_col] > 0]
            
            if len(df_sub) < 100:
                continue
            
            feature_std = (df_sub[feature] - df_sub[feature].mean()) / df_sub[feature].std()
            df_sub = df_sub.copy()
            df_sub['feature_std'] = feature_std
            
            cox_cols = [time_col, event_col, 'feature_std'] + available_covs
            df_cox = df_sub[cox_cols].copy()
            
            cph = CoxPHFitter(penalizer=penalizer)
            cph.fit(df_cox, duration_col=time_col, event_col=event_col)
            
            summary = cph.summary
            
            if 'feature_std' in summary.index:
                row = summary.loc['feature_std']
                coef = row['coef']
                se = row['se(coef)']
                hr = row['exp(coef)']
                p_value = row['p']
                z = row['z']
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
    
    df_results = pd.DataFrame(results)
    
    # Compute FDR q-values using Benjamini-Hochberg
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


def run_kidney_nockd(omics_type):
    """Run Kidney Cox regression restricted to non-CKD participants."""
    print(f"\n{'='*70}")
    print(f"KIDNEY COX ANALYSIS - NO BASELINE CKD ({omics_type})")
    print(f"{'='*70}")
    
    # Load kidney data
    file_path = ANALYSIS_DIR / omics_type / f"kidney_cox_{omics_type}.csv"
    df = pd.read_csv(file_path)
    print(f"Loaded kidney data: {len(df):,} rows")
    print(f"Incident kidney events (all): {df['event'].sum():,} ({df['event'].mean()*100:.2f}%)")
    
    # Show baseline eGFR and UACR distributions before filtering
    print(f"\n--- Before CKD exclusion ---")
    print(f"baseline_egfr: mean={df['baseline_egfr'].mean():.1f}, "
          f"median={df['baseline_egfr'].median():.1f}, "
          f"available={df['baseline_egfr'].notna().sum():,}")
    print(f"UACR: mean={df['uacr_mg_g_combined'].mean():.1f}, "
          f"median={df['uacr_mg_g_combined'].median():.1f}, "
          f"available={df['uacr_mg_g_combined'].notna().sum():,}")
    
    # Show how many are excluded by each criterion
    n_low_egfr = (df['baseline_egfr'] < EGFR_THRESHOLD).sum()
    n_high_uacr = (df['uacr_mg_g_combined'] >= UACR_THRESHOLD).sum()
    n_either = ((df['baseline_egfr'] < EGFR_THRESHOLD) | (df['uacr_mg_g_combined'] >= UACR_THRESHOLD)).sum()
    print(f"\nCKD exclusion criteria:")
    print(f"  eGFR < {EGFR_THRESHOLD}: {n_low_egfr:,} participants")
    print(f"  UACR >= {UACR_THRESHOLD}: {n_high_uacr:,} participants")
    print(f"  Either (excluded): {n_either:,} participants")
    
    # Apply CKD exclusion: keep only eGFR >= 60 AND UACR < 30
    mask = (df['baseline_egfr'] >= EGFR_THRESHOLD) & (df['uacr_mg_g_combined'] < UACR_THRESHOLD)
    df_nockd = df[mask].copy()
    
    print(f"\n--- After CKD exclusion ---")
    print(f"Remaining participants: {len(df_nockd):,} ({len(df_nockd)/len(df)*100:.1f}%)")
    print(f"Incident kidney events: {df_nockd['event'].sum():,} ({df_nockd['event'].mean()*100:.2f}%)")
    print(f"Mean follow-up: {df_nockd['time'].mean():.2f} years")
    
    if df_nockd['event'].sum() < 10:
        print("WARNING: Very few events after CKD exclusion. Results may be unreliable.")
    
    # Get omics features
    omics_cols = get_omics_features(df_nockd)
    print(f"Omics features: {len(omics_cols)}")
    
    # Set covariates based on omics type
    if omics_type == 'proteomics':
        covariates = BASE_COVARIATES + ['smoking_status'] + RENAL_EXTRA_COX
    else:  # metabolomics - no smoking
        covariates = BASE_COVARIATES + RENAL_EXTRA_COX
    
    available_covs = [c for c in covariates if c in df_nockd.columns]
    print(f"Covariates: {available_covs}")
    
    # Run Cox regression
    print("Running penalized Cox regression (penalizer=0.01)...")
    results = run_cox_regression(df_nockd, 'time', 'event', omics_cols, covariates, penalizer=0.01)
    
    # Save results
    output_file = OUTPUT_DIR / f"kidney_cox_{omics_type}_nockd_results.csv"
    results.to_csv(output_file, index=False)
    print(f"Saved: {output_file}")
    print(f"  Significant (FDR < 0.05): {(results['fdr_q'] < 0.05).sum()}")
    
    return results


if __name__ == "__main__":
    start = time.time()
    
    print("="*70)
    print("SENSITIVITY ANALYSIS: KIDNEY COX - NO BASELINE CKD")
    print("="*70)
    print(f"Exclusion criteria: eGFR < {EGFR_THRESHOLD} OR UACR >= {UACR_THRESHOLD}")
    print("Covariates (proteomics): sex, age, smoking, PC1-10, baseline_egfr, UACR")
    print("Covariates (metabolomics): sex, age, PC1-10, baseline_egfr, UACR")
    print("="*70)
    
    kidney_met = run_kidney_nockd('metabolomics')
    kidney_prot = run_kidney_nockd('proteomics')
    
    elapsed = time.time() - start
    print(f"\n{'='*70}")
    print(f"KIDNEY NO-CKD ANALYSES COMPLETE")
    print(f"{'='*70}")
    print(f"Total time: {elapsed/60:.1f} minutes")
    print(f"Metabolomics: {(kidney_met['fdr_q'] < 0.05).sum()}/{len(kidney_met)} significant")
    print(f"Proteomics: {(kidney_prot['fdr_q'] < 0.05).sum()}/{len(kidney_prot)} significant")
