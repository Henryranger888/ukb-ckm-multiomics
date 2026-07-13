#!/usr/bin/env python3
"""
Create Supplementary Tables S1-S20 from association study results.
Columns: Protein/Metabolite, N, Effect Size, 95% CI, P-value, FDR Q
First sheet = index of all sheets.
"""

import pandas as pd
import numpy as np
from pathlib import Path

INPUT_DIR = Path("/path/to/data/ukb_analysis/association_study_v0129")
OUTPUT_FILE = Path("/path/to/data/ukb_analysis/Supplementary_Tables_Association.xlsx")

# S1-S20 mapping: (sheet_name, filename, description, model_type, omic_type)
# model_type: "linear" or "cox"
# omic_type: "proteomics" or "metabolomics"
SHEETS = [
    ("S1",  "bmi_lm_proteomics_results.csv",              "BMI – Proteomics (Linear)",            "linear", "proteomics"),
    ("S2",  "bmi_lm_metabolomics_results.csv",             "BMI – Metabolomics (Linear)",           "linear", "metabolomics"),
    ("S3",  "hdl_lm_proteomics_results.csv",               "HDL – Proteomics (Linear)",             "linear", "proteomics"),
    ("S4",  "hdl_lm_metabolomics_results.csv",             "HDL – Metabolomics (Linear)",           "linear", "metabolomics"),
    ("S5",  "ldl_adjusted_lm_proteomics_results.csv",      "LDL (adjusted) – Proteomics (Linear)",  "linear", "proteomics"),
    ("S6",  "ldl_adjusted_lm_metabolomics_results.csv",    "LDL (adjusted) – Metabolomics (Linear)","linear", "metabolomics"),
    ("S7",  "tg_lm_proteomics_results.csv",                "TG – Proteomics (Linear)",              "linear", "proteomics"),
    ("S8",  "tg_lm_metabolomics_results.csv",              "TG – Metabolomics (Linear)",            "linear", "metabolomics"),
    ("S9",  "sbp_adjusted_lm_proteomics_results.csv",      "SBP (adjusted) – Proteomics (Linear)",  "linear", "proteomics"),
    ("S10", "sbp_adjusted_lm_metabolomics_results.csv",    "SBP (adjusted) – Metabolomics (Linear)","linear", "metabolomics"),
    ("S11", "dbp_adjusted_lm_proteomics_results.csv",      "DBP (adjusted) – Proteomics (Linear)",  "linear", "proteomics"),
    ("S12", "dbp_adjusted_lm_metabolomics_results.csv",    "DBP (adjusted) – Metabolomics (Linear)","linear", "metabolomics"),
    ("S13", "egfr_slope_lm_proteomics_results.csv",        "eGFR Slope – Proteomics (Linear)",      "linear", "proteomics"),
    ("S14", "egfr_slope_lm_metabolomics_results.csv",      "eGFR Slope – Metabolomics (Linear)",    "linear", "metabolomics"),
    ("S15", "cad_cox_proteomics_results.csv",              "CAD – Proteomics (Cox)",                "cox",    "proteomics"),
    ("S16", "cad_cox_metabolomics_results.csv",            "CAD – Metabolomics (Cox)",              "cox",    "metabolomics"),
    ("S17", "t2dm_cox_proteomics_results.csv",             "T2DM – Proteomics (Cox)",               "cox",    "proteomics"),
    ("S18", "t2dm_cox_metabolomics_results.csv",           "T2DM – Metabolomics (Cox)",             "cox",    "metabolomics"),
    ("S19", "kidney_cox_proteomics_results.csv",           "Kidney – Proteomics (Cox)",             "cox",    "proteomics"),
    ("S20", "kidney_cox_metabolomics_results.csv",         "Kidney – Metabolomics (Cox)",           "cox",    "metabolomics"),
]


def fmt_pval(val):
    """Format p-value: replace 0 with <1E-300."""
    if pd.isna(val):
        return val
    if val == 0:
        return '<1E-300'
    return val


def process_linear(df, omic_type):
    """Process linear regression results."""
    id_col = "Protein" if omic_type == "proteomics" else "Metabolite"
    
    # Compute 95% CI from beta ± 1.96*se
    ci_lower = df['beta'] - 1.96 * df['se']
    ci_upper = df['beta'] + 1.96 * df['se']
    ci_str = ci_lower.round(4).astype(str) + " – " + ci_upper.round(4).astype(str)
    
    out = pd.DataFrame({
        id_col:         df['feature'],
        'N':            df['n_samples'],
        'Beta':         df['beta'].round(4),
        '95% CI':       ci_str,
        'P-value':      df['p_value'].apply(fmt_pval),
        'FDR Q':        df['fdr_q'].apply(fmt_pval),
    })
    return out


def process_cox(df, omic_type):
    """Process Cox regression results."""
    id_col = "Protein" if omic_type == "proteomics" else "Metabolite"
    
    # Effect size = HR; 95% CI from hr_lower_95 – hr_upper_95
    ci_str = df['hr_lower_95'].round(4).astype(str) + " – " + df['hr_upper_95'].round(4).astype(str)
    
    out = pd.DataFrame({
        id_col:         df['feature'],
        'N':            df['n_samples'],
        'HR':           df['hr'].round(4),
        '95% CI':       ci_str,
        'P-value':      df['p_value'].apply(fmt_pval),
        'FDR Q':        df['fdr_q'].apply(fmt_pval),
    })
    return out


print("Creating Supplementary Tables S1-S20...")
print(f"Output: {OUTPUT_FILE}\n")

# Build index data
index_rows = []

with pd.ExcelWriter(OUTPUT_FILE, engine="openpyxl") as writer:
    # Write index sheet first (placeholder, will fill after loop)
    for sheet_name, filename, description, model_type, omic_type in SHEETS:
        filepath = INPUT_DIR / filename
        df = pd.read_csv(filepath)
        
        if model_type == "linear":
            out = process_linear(df, omic_type)
        else:
            out = process_cox(df, omic_type)
        
        out.to_excel(writer, sheet_name=sheet_name, index=False)
        
        index_rows.append({
            'Sheet': sheet_name,
            'Description': description,
            'N Features': len(out),
        })
        
        print(f"  {sheet_name}: {description} ({len(out):,} rows)")
    
    # Write index sheet
    index_df = pd.DataFrame(index_rows)
    index_df.to_excel(writer, sheet_name="Index", index=False)
    
    # Move Index sheet to the first position
    wb = writer.book
    wb.move_sheet("Index", offset=-(len(SHEETS)))

print(f"\n✓ Saved: {OUTPUT_FILE}")
print(f"  Total sheets: {len(SHEETS) + 1} (Index + S1-S20)")
