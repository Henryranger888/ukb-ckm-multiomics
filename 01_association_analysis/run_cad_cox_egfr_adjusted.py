#!/usr/bin/env python3
"""
Sensitivity Analysis: CAD Cox with baseline eGFR adjustment
===========================================================
Same as original CAD Cox regression (run_adjusted_analyses.py)
but adds baseline_egfr as an additional covariate.

Original covariates: sex, age_at_baseline, smoking_status, PC1-10
New covariates:      sex, age_at_baseline, smoking_status, PC1-10, baseline_egfr

Since the CAD dataset does not contain baseline_egfr,
we merge it from the kidney dataset (matched on eid).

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

# Covariates: original CAD covariates + baseline_egfr
CAD_EGFR_COVARIATES = ['sex', 'age_at_baseline', 'smoking_status',
                       'pc1', 'pc2', 'pc3', 'pc4', 'pc5', 'pc6', 'pc7', 'pc8', 'pc9', 'pc10',
                       'baseline_egfr']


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
                 'cad_event', 'cad_time',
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


def run_cad_egfr_adjusted(omics_type):
    """Run CAD Cox regression with baseline_egfr as additional covariate."""
    print(f"\n{'='*70}")
    print(f"CAD COX ANALYSIS - eGFR ADJUSTED ({omics_type})")
    print(f"{'='*70}")
    
    # Load CAD data
    cad_path = ANALYSIS_DIR / omics_type / f"cad_cox_{omics_type}.csv"
    df = pd.read_csv(cad_path)
    print(f"Loaded CAD data: {len(df):,} rows")
    print(f"Incident CAD events: {df['event'].sum():,} ({df['event'].mean()*100:.1f}%)")
    print(f"Mean follow-up: {df['time'].mean():.2f} years")
    
    # Merge baseline_egfr from kidney dataset
    kidney_path = ANALYSIS_DIR / omics_type / f"kidney_cox_{omics_type}.csv"
    kidney_df = pd.read_csv(kidney_path, usecols=['eid', 'baseline_egfr'])
    print(f"\nMerging baseline_egfr from kidney dataset ({len(kidney_df):,} rows)...")
    
    df = df.merge(kidney_df[['eid', 'baseline_egfr']], on='eid', how='left')
    n_egfr = df['baseline_egfr'].notna().sum()
    print(f"baseline_egfr available: {n_egfr:,}/{len(df):,} ({n_egfr/len(df)*100:.1f}%)")
    print(f"baseline_egfr stats: mean={df['baseline_egfr'].mean():.1f}, median={df['baseline_egfr'].median():.1f}")
    
    # Get omics features
    omics_cols = get_omics_features(df)
    print(f"Omics features: {len(omics_cols)}")
    
    # Print covariates
    available_covs = [c for c in CAD_EGFR_COVARIATES if c in df.columns]
    print(f"Covariates: {available_covs}")
    
    # Run Cox regression
    print("Running penalized Cox regression (penalizer=0.01)...")
    results = run_cox_regression(df, 'time', 'event', omics_cols, CAD_EGFR_COVARIATES, penalizer=0.01)
    
    # Save results
    output_file = OUTPUT_DIR / f"cad_cox_{omics_type}_egfr_adjusted_results.csv"
    results.to_csv(output_file, index=False)
    print(f"Saved: {output_file}")
    print(f"  Significant (FDR < 0.05): {(results['fdr_q'] < 0.05).sum()}")
    
    return results


if __name__ == "__main__":
    start = time.time()
    
    print("="*70)
    print("SENSITIVITY ANALYSIS: CAD COX WITH BASELINE eGFR ADJUSTMENT")
    print("="*70)
    print("Original covariates: sex, age, smoking, PC1-10")
    print("Added covariate:     baseline_egfr")
    print("="*70)
    
    cad_met = run_cad_egfr_adjusted('metabolomics')
    cad_prot = run_cad_egfr_adjusted('proteomics')
    
    elapsed = time.time() - start
    print(f"\n{'='*70}")
    print(f"CAD eGFR-ADJUSTED ANALYSES COMPLETE")
    print(f"{'='*70}")
    print(f"Total time: {elapsed/60:.1f} minutes")
    print(f"Metabolomics: {(cad_met['fdr_q'] < 0.05).sum()}/{len(cad_met)} significant")
    print(f"Proteomics: {(cad_prot['fdr_q'] < 0.05).sum()}/{len(cad_prot)} significant")
