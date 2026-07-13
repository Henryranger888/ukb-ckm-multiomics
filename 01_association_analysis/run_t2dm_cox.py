#!/usr/bin/env python3
"""
Run T2DM Cox analyses only (since linear analyses completed)
"""

import pandas as pd
import numpy as np
from scipy import stats
from lifelines import CoxPHFitter
import warnings
import os
import time

warnings.filterwarnings('ignore')

ANALYSIS_DIR = "/path/to/data/ukb_analysis/analysis_data_winsorized"
OUTPUT_DIR = "/path/to/data/ukb_analysis/ridge_results"

COX_COVARIATES = ['sex', 'age_at_baseline', 'pc1', 'pc2', 'pc3', 'pc4', 'pc5', 
                  'pc6', 'pc7', 'pc8', 'pc9', 'pc10']


def get_omics_features(df):
    """Extract omics feature columns from dataframe."""
    non_omics = ['eid', 'visit_index', 'rn', 'baseline_date', 'outcome',
                 'ldl_baseline', 'sbp_baseline', 'dbp_baseline', 
                 'baseline_lipid_lowering_drug', 'baseline_bp_lowering_drug',
                 't2dm_event', 't2dm_time', 'max_followup_years', 'is_deceased',
                 'time', 'event', 'incident_t2dm', 'follow_up_years', 'censor_date',
                 'sex', 'age_at_baseline', 'smoking_status', 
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
    
    # Compute FDR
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


def run_t2dm_analysis(omics_type):
    """Run T2DM Cox regression analysis."""
    print(f"\n{'='*70}")
    print(f"T2DM COX ANALYSIS ({omics_type})")
    print(f"{'='*70}")
    
    file_path = f"{ANALYSIS_DIR}/{omics_type}/t2dm_cox_{omics_type}.csv"
    df = pd.read_csv(file_path)
    print(f"Loaded {len(df):,} rows")
    print(f"Incident T2DM events: {df['event'].sum():,} ({df['event'].mean()*100:.1f}%)")
    print(f"Mean follow-up: {df['time'].mean():.2f} years")
    
    omics_cols = get_omics_features(df)
    print(f"Omics features: {len(omics_cols)}")
    
    print("Running penalized Cox regression (penalizer=0.01)...")
    results = run_cox_regression(df, 'time', 'event', omics_cols, COX_COVARIATES, penalizer=0.01)
    
    output_file = f"{OUTPUT_DIR}/t2dm_cox_{omics_type}_results.csv"
    results.to_csv(output_file, index=False)
    print(f"Saved: {output_file}")
    print(f"  Significant (FDR < 0.05): {(results['fdr_q'] < 0.05).sum()}")
    
    return results


if __name__ == "__main__":
    start = time.time()
    
    t2dm_met = run_t2dm_analysis('metabolomics')
    t2dm_prot = run_t2dm_analysis('proteomics')
    
    elapsed = time.time() - start
    print(f"\n{'='*70}")
    print(f"T2DM ANALYSES COMPLETE")
    print(f"{'='*70}")
    print(f"Total time: {elapsed/60:.1f} minutes")
    print(f"Metabolomics: {(t2dm_met['fdr_q'] < 0.05).sum()}/{len(t2dm_met)} significant")
    print(f"Proteomics: {(t2dm_prot['fdr_q'] < 0.05).sum()}/{len(t2dm_prot)} significant")
