#!/usr/bin/env python3
"""
Cox Proportional Hazards Regression for UKB Incidence Outcomes
---------------------------------------------------------------
Runs Cox regression for:
- CAD incidence (ukb_cad_incidence.csv)
- Kidney events (ukb_kidney_incidence.csv)  
- T2DM incidence (ukb_t2dm_incidence.csv)

Requires: lifelines, pandas, numpy
"""

import pandas as pd
import numpy as np
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
import warnings
import os

warnings.filterwarnings('ignore')

# Paths
DATA_DIR = "/path/to/data/ukb_downloads/extracted_parquet/exports"
OUTPUT_DIR = "/path/to/data/ukb_downloads/extracted_parquet/exports"

# Outcome configurations
OUTCOMES = {
    'cad': {
        'file': 'ukb_cad_incidence.csv',
        'event_col': 'incident_cad',
        'time_col': 'follow_up_years',
        'name': 'Coronary Artery Disease'
    },
    'kidney': {
        'file': 'ukb_kidney_incidence.csv',
        'event_col': 'incident_kidney_event',
        'time_col': 'follow_up_years',
        'name': 'Kidney Events'
    },
    't2dm': {
        'file': 'ukb_t2dm_incidence.csv',
        'event_col': 'incident_t2dm',
        'time_col': 'follow_up_years',
        'name': 'Type 2 Diabetes'
    }
}

# Basic covariates (adjust based on your data)
COVARIATES = ['sex', 'age_at_baseline']


def load_outcome_data(outcome_key):
    """Load outcome data from CSV."""
    config = OUTCOMES[outcome_key]
    filepath = os.path.join(DATA_DIR, config['file'])
    
    print(f"\nLoading {config['name']} data from {filepath}...")
    df = pd.read_csv(filepath)
    
    # Basic info
    print(f"  Total rows: {len(df):,}")
    print(f"  Events: {df[config['event_col']].sum():,}")
    print(f"  Event rate: {df[config['event_col']].mean()*100:.2f}%")
    
    return df


def prepare_cox_data(df, outcome_key, additional_covariates=None):
    """Prepare data for Cox regression."""
    config = OUTCOMES[outcome_key]
    
    # Required columns
    required = [config['event_col'], config['time_col']] + COVARIATES
    if additional_covariates:
        required += additional_covariates
    
    # Filter to complete cases
    df_cox = df[required].copy()
    df_cox = df_cox.dropna()
    
    # Ensure positive follow-up time
    df_cox = df_cox[df_cox[config['time_col']] > 0]
    
    print(f"  After filtering: {len(df_cox):,} complete cases")
    
    return df_cox


def run_cox_regression(df, outcome_key, penalizer=0.01):
    """Run Cox proportional hazards regression."""
    config = OUTCOMES[outcome_key]
    
    print(f"\n{'='*60}")
    print(f"Cox Regression: {config['name']}")
    print(f"{'='*60}")
    
    # Prepare data
    df_cox = prepare_cox_data(df, outcome_key)
    
    # Fit Cox model
    cph = CoxPHFitter(penalizer=penalizer)
    
    try:
        cph.fit(
            df_cox, 
            duration_col=config['time_col'], 
            event_col=config['event_col']
        )
        
        # Print summary
        print("\nModel Summary:")
        cph.print_summary()
        
        # Calculate C-index
        c_index = concordance_index(
            df_cox[config['time_col']],
            -cph.predict_partial_hazard(df_cox),
            df_cox[config['event_col']]
        )
        print(f"\nConcordance Index: {c_index:.4f}")
        
        # Get results dataframe
        results = cph.summary.copy()
        results['outcome'] = outcome_key
        results['c_index'] = c_index
        
        return results, cph
        
    except Exception as e:
        print(f"Error fitting model: {e}")
        return None, None


def run_all_outcomes():
    """Run Cox regression for all outcomes."""
    all_results = []
    
    for outcome_key in OUTCOMES.keys():
        try:
            df = load_outcome_data(outcome_key)
            results, model = run_cox_regression(df, outcome_key)
            
            if results is not None:
                all_results.append(results)
                
        except Exception as e:
            print(f"Error processing {outcome_key}: {e}")
    
    # Combine results
    if all_results:
        combined = pd.concat(all_results, ignore_index=False)
        output_path = os.path.join(OUTPUT_DIR, 'cox_regression_results.csv')
        combined.to_csv(output_path)
        print(f"\n\nResults saved to: {output_path}")
        return combined
    
    return None


if __name__ == "__main__":
    print("="*60)
    print("UKB Cox Proportional Hazards Analysis")
    print("="*60)
    
    results = run_all_outcomes()
    
    if results is not None:
        print("\n\nSummary of Hazard Ratios:")
        print("-"*40)
        for outcome in OUTCOMES.keys():
            outcome_results = results[results['outcome'] == outcome]
            if len(outcome_results) > 0:
                print(f"\n{OUTCOMES[outcome]['name']}:")
                print(outcome_results[['exp(coef)', 'exp(coef) lower 95%', 'exp(coef) upper 95%', 'p']])
