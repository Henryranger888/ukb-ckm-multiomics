#!/usr/bin/env python3
"""
Linear Regression for UKB Continuous Outcomes
----------------------------------------------
Runs linear regression for:
- eGFR slope (ukb_egfr_slope.csv)
- LDL (ukb_ldl.csv)
- HDL (ukb_hdl.csv)
- Triglycerides (ukb_tg.csv)
- BMI (ukb_bmi.csv)
- SBP (ukb_sbp.csv)
- DBP (ukb_dbp.csv)

Requires: pandas, numpy, statsmodels, scipy
"""

import pandas as pd
import numpy as np
import statsmodels.api as sm
from scipy import stats
import warnings
import os

warnings.filterwarnings('ignore')

# Paths
DATA_DIR = "/path/to/data/ukb_downloads/extracted_parquet/exports"
OUTPUT_DIR = "/path/to/data/ukb_downloads/extracted_parquet/exports"

# Outcome configurations
OUTCOMES = {
    'egfr_slope': {
        'file': 'ukb_egfr_slope.csv',
        'outcome_col': 'egfr_slope_per_year',
        'name': 'eGFR Slope (mL/min/1.73m²/year)',
        'baseline_col': 'baseline_egfr'
    },
    'ldl': {
        'file': 'ukb_ldl.csv',
        'outcome_col': 'ldl_slope_per_year',
        'name': 'LDL Slope (mmol/L/year)',
        'baseline_col': 'ldl_baseline'
    },
    'hdl': {
        'file': 'ukb_hdl.csv',
        'outcome_col': 'hdl_slope_per_year',
        'name': 'HDL Slope (mmol/L/year)',
        'baseline_col': 'hdl_baseline'
    },
    'tg': {
        'file': 'ukb_tg.csv',
        'outcome_col': 'tg_slope_per_year',
        'name': 'Triglycerides Slope (mmol/L/year)',
        'baseline_col': 'tg_baseline'
    },
    'bmi': {
        'file': 'ukb_bmi.csv',
        'outcome_col': 'bmi_slope_per_year',
        'name': 'BMI Slope (kg/m²/year)',
        'baseline_col': 'bmi_baseline'
    },
    'sbp': {
        'file': 'ukb_sbp.csv',
        'outcome_col': 'sbp_slope_per_year',
        'name': 'SBP Slope (mmHg/year)',
        'baseline_col': 'sbp_baseline'
    },
    'dbp': {
        'file': 'ukb_dbp.csv',
        'outcome_col': 'dbp_slope_per_year',
        'name': 'DBP Slope (mmHg/year)',
        'baseline_col': 'dbp_baseline'
    }
}

# Basic covariates
COVARIATES = ['sex', 'age_at_baseline']


def load_outcome_data(outcome_key):
    """Load outcome data from CSV."""
    config = OUTCOMES[outcome_key]
    filepath = os.path.join(DATA_DIR, config['file'])
    
    print(f"\nLoading {config['name']} data from {filepath}...")
    df = pd.read_csv(filepath)
    
    # Basic info
    print(f"  Total rows: {len(df):,}")
    non_null = df[config['outcome_col']].notna().sum()
    print(f"  Non-null outcomes: {non_null:,}")
    
    return df


def prepare_linear_data(df, outcome_key, additional_covariates=None):
    """Prepare data for linear regression."""
    config = OUTCOMES[outcome_key]
    
    # Required columns
    required = [config['outcome_col'], config['baseline_col']] + COVARIATES
    if additional_covariates:
        required += additional_covariates
    
    # Filter to complete cases
    df_lm = df[required].copy()
    df_lm = df_lm.dropna()
    
    print(f"  After filtering: {len(df_lm):,} complete cases")
    
    return df_lm


def run_linear_regression(df, outcome_key):
    """Run linear regression."""
    config = OUTCOMES[outcome_key]
    
    print(f"\n{'='*60}")
    print(f"Linear Regression: {config['name']}")
    print(f"{'='*60}")
    
    # Prepare data
    df_lm = prepare_linear_data(df, outcome_key)
    
    if len(df_lm) < 100:
        print(f"Insufficient data: {len(df_lm)} rows")
        return None
    
    # Define X and y
    y = df_lm[config['outcome_col']]
    X = df_lm[[config['baseline_col']] + COVARIATES]
    X = sm.add_constant(X)
    
    try:
        # Fit OLS model
        model = sm.OLS(y, X).fit()
        
        # Print summary
        print("\nModel Summary:")
        print(model.summary())
        
        # Get results
        results = pd.DataFrame({
            'coef': model.params,
            'std_err': model.bse,
            't_value': model.tvalues,
            'p_value': model.pvalues,
            'ci_lower': model.conf_int()[0],
            'ci_upper': model.conf_int()[1]
        })
        results['outcome'] = outcome_key
        results['r_squared'] = model.rsquared
        results['adj_r_squared'] = model.rsquared_adj
        results['n'] = len(df_lm)
        
        print(f"\nR-squared: {model.rsquared:.4f}")
        print(f"Adjusted R-squared: {model.rsquared_adj:.4f}")
        
        return results
        
    except Exception as e:
        print(f"Error fitting model: {e}")
        return None


def run_all_outcomes():
    """Run linear regression for all outcomes."""
    all_results = []
    
    for outcome_key in OUTCOMES.keys():
        try:
            df = load_outcome_data(outcome_key)
            results = run_linear_regression(df, outcome_key)
            
            if results is not None:
                all_results.append(results)
                
        except Exception as e:
            print(f"Error processing {outcome_key}: {e}")
    
    # Combine results
    if all_results:
        combined = pd.concat(all_results, ignore_index=False)
        output_path = os.path.join(OUTPUT_DIR, 'linear_regression_results.csv')
        combined.to_csv(output_path)
        print(f"\n\nResults saved to: {output_path}")
        return combined
    
    return None


if __name__ == "__main__":
    print("="*60)
    print("UKB Linear Regression Analysis")
    print("="*60)
    
    results = run_all_outcomes()
    
    if results is not None:
        print("\n\nSummary by Outcome:")
        print("-"*40)
        for outcome in OUTCOMES.keys():
            outcome_results = results[results['outcome'] == outcome]
            if len(outcome_results) > 0:
                r2 = outcome_results['r_squared'].iloc[0]
                n = outcome_results['n'].iloc[0]
                print(f"{OUTCOMES[outcome]['name']}: R²={r2:.4f}, n={n:,}")
