#!/usr/bin/env python3
"""
Create Table 2: Kidney Outcome Genetics Integration (Tier 1 only)
Combines observational association with colocalization and SMR/HEIDI results
"""

import pandas as pd
import numpy as np
from pathlib import Path

# Paths
ANALYSIS_DIR = Path("/path/to/data/ukb_analysis")
OUTPUT_FILE = ANALYSIS_DIR / "table2_kidney_genetics_tier1.csv"

print("=" * 70)
print("Table 2: Kidney Outcome Genetics Integration (Tier 1)")
print("=" * 70)

# ============================================================================
# Step 1: Load SMR/HEIDI/Coloc data for eGFR
# ============================================================================
print("\n[1/5] Loading SMR/Coloc data for eGFR...")

# Load eGFR pGWAS (proteomics)
egfr_prot_smr = pd.read_csv(ANALYSIS_DIR / "check_smr/eGFR_pGWAS.tsv", sep='\t')
egfr_prot_smr['Omics'] = 'Proteomics'
egfr_prot_smr = egfr_prot_smr.rename(columns={'Gene': 'Biomarker'})
print(f"  eGFR Proteomics SMR: {len(egfr_prot_smr)} loci")

# Load eGFR mGWAS (metabolomics)
egfr_metab_smr = pd.read_csv(ANALYSIS_DIR / "check_smr/eGFR_mGWAS.tsv", sep='\t')
egfr_metab_smr['Omics'] = 'Metabolomics'
egfr_metab_smr = egfr_metab_smr.rename(columns={'Metabolite': 'Biomarker'})
print(f"  eGFR Metabolomics SMR: {len(egfr_metab_smr)} loci")

# ============================================================================
# Step 2: Load Tier 1 data
# ============================================================================
print("\n[2/5] Loading Tier 1 SMR-positive list...")

tier1 = pd.read_csv(ANALYSIS_DIR / "comprehensive_summary/tier1_smr_positive.csv")
tier1_egfr = tier1[tier1['trait'] == 'eGFR'].copy()
print(f"  Tier 1 eGFR entries: {len(tier1_egfr)}")
print(f"    Proteomics: {len(tier1_egfr[tier1_egfr['omic_type'] == 'proteomics'])}")
print(f"    Metabolomics: {len(tier1_egfr[tier1_egfr['omic_type'] == 'metabolomics'])}")

# ============================================================================
# Step 3: Load Association Study Results for eGFR slope and Kidney Cox
# ============================================================================
print("\n[3/5] Loading association study results...")

# eGFR slope - linear model
egfr_slope_prot = pd.read_csv(ANALYSIS_DIR / "association_study_v0129/egfr_slope_lm_proteomics_results.csv")
egfr_slope_prot['Omics'] = 'Proteomics'
egfr_slope_prot['Outcome'] = 'eGFR Slope'
egfr_slope_prot['Model'] = 'Linear'
egfr_slope_prot = egfr_slope_prot.rename(columns={'feature': 'Biomarker', 'beta': 'Effect', 'p_value': 'P', 'fdr_q': 'FDR'})
print(f"  eGFR Slope Proteomics: {len(egfr_slope_prot)} features")

egfr_slope_metab = pd.read_csv(ANALYSIS_DIR / "association_study_v0129/egfr_slope_lm_metabolomics_results.csv")
egfr_slope_metab['Omics'] = 'Metabolomics'
egfr_slope_metab['Outcome'] = 'eGFR Slope'
egfr_slope_metab['Model'] = 'Linear'
egfr_slope_metab = egfr_slope_metab.rename(columns={'feature': 'Biomarker', 'beta': 'Effect', 'p_value': 'P', 'fdr_q': 'FDR'})
print(f"  eGFR Slope Metabolomics: {len(egfr_slope_metab)} features")

# Kidney event - Cox model
kidney_prot = pd.read_csv(ANALYSIS_DIR / "association_study_v0129/kidney_cox_proteomics_results.csv")
kidney_prot['Omics'] = 'Proteomics'
kidney_prot['Outcome'] = 'Kidney Event'
kidney_prot['Model'] = 'Cox'
kidney_prot = kidney_prot.rename(columns={'feature': 'Biomarker', 'hr': 'Effect', 'p_value': 'P', 'fdr_q': 'FDR'})
print(f"  Kidney Event Proteomics: {len(kidney_prot)} features")

kidney_metab = pd.read_csv(ANALYSIS_DIR / "association_study_v0129/kidney_cox_metabolomics_results.csv")
kidney_metab['Omics'] = 'Metabolomics'
kidney_metab['Outcome'] = 'Kidney Event'
kidney_metab['Model'] = 'Cox'
kidney_metab = kidney_metab.rename(columns={'feature': 'Biomarker', 'hr': 'Effect', 'p_value': 'P', 'fdr_q': 'FDR'})
print(f"  Kidney Event Metabolomics: {len(kidney_metab)} features")

# ============================================================================
# Step 4: Merge data into Table 2 format
# ============================================================================
print("\n[4/5] Building Table 2...")

# Get unique Tier 1 biomarkers for eGFR
tier1_biomarkers = tier1_egfr[['omic_type', 'feature', 'best_smr_p', 'has_locus_pass_both', 
                                'pass_both_smr_p', 'pass_both_heidi_p', 'n_loci', 'tier1', 'tier2']].copy()
tier1_biomarkers = tier1_biomarkers.rename(columns={
    'omic_type': 'Omics',
    'feature': 'Biomarker',
    'best_smr_p': 'Best_SMR_P',
    'has_locus_pass_both': 'Has_HEIDI_Pass_Locus',
    'pass_both_smr_p': 'HEIDI_Pass_SMR_P',
    'pass_both_heidi_p': 'HEIDI_Pass_HEIDI_P',
    'n_loci': 'N_Loci',
    'tier1': 'Tier1',
    'tier2': 'Tier2'
})

# Capitalize Omics
tier1_biomarkers['Omics'] = tier1_biomarkers['Omics'].str.capitalize()

# Combine SMR data
smr_combined = pd.concat([egfr_prot_smr, egfr_metab_smr], ignore_index=True)

# Get best locus for each biomarker (highest PP.H4)
smr_best = smr_combined.loc[smr_combined.groupby(['Biomarker', 'Omics'])['Coloc_PP.H4'].idxmax()]

# Merge Tier 1 with SMR data
table2_smr = tier1_biomarkers.merge(
    smr_best[['Biomarker', 'Omics', 'Chr', 'Pos', 'Coloc_Lead_SNP', 'Coloc_PP.H4', 
              'SMR_topSNP', 'SMR_b_SMR', 'SMR_p_SMR', 'SMR_p_HEIDI', 'HEIDI_Status']],
    on=['Biomarker', 'Omics'],
    how='left'
)

# Combine association data
assoc_combined = pd.concat([egfr_slope_prot, egfr_slope_metab, kidney_prot, kidney_metab], ignore_index=True)

# Build final table - one row per biomarker-outcome pair
rows = []

for _, row in table2_smr.iterrows():
    biomarker = row['Biomarker']
    omics = row['Omics']
    
    # Get association results for this biomarker
    assoc_data = assoc_combined[(assoc_combined['Biomarker'].str.lower() == biomarker.lower()) & 
                                 (assoc_combined['Omics'] == omics)]
    
    for _, assoc_row in assoc_data.iterrows():
        new_row = {
            # Section A: Biomarker and direction
            'Biomarker': biomarker,
            'Omics': omics,
            'Outcome': assoc_row['Outcome'],
            'Effect_Direction': '↑' if assoc_row['Effect'] > 1 else '↓' if assoc_row['Effect'] < 1 else '—',
            
            # Section B: Observational association
            'Model': assoc_row['Model'],
            'Effect': assoc_row['Effect'],
            'P_Value': assoc_row['P'],
            'FDR_Q': assoc_row['FDR'],
            'N': assoc_row.get('n_samples', ''),
            'N_Events': assoc_row.get('n_events', ''),
            
            # Section C: Colocalization
            'Locus': f"{int(row['Chr']) if pd.notna(row.get('Chr')) else ''}:{int(row['Pos']) if pd.notna(row.get('Pos')) else ''}" if pd.notna(row.get('Chr')) else '',
            'Lead_SNP': row.get('Coloc_Lead_SNP', ''),
            'PP_H4': row.get('Coloc_PP.H4', ''),
            'N_Loci': row['N_Loci'],
            
            # Section D: SMR and HEIDI
            'SMR_Effect': row.get('SMR_b_SMR', ''),
            'SMR_P': row.get('SMR_p_SMR', ''),
            'HEIDI_P': row.get('SMR_p_HEIDI', ''),
            'HEIDI_Status': row.get('HEIDI_Status', ''),
            'Instrument_SNP': row.get('SMR_topSNP', ''),
            
            # Tier info
            'Tier1_SMR_Positive': row['Tier1'],
            'Tier2_Assoc_FDR_Pass': row['Tier2'],
        }
        rows.append(new_row)

table2 = pd.DataFrame(rows)

# Format Effect Direction for Cox models
def format_effect_direction(row):
    if row['Model'] == 'Cox':
        return '↑ risk' if row['Effect'] > 1 else '↓ risk'
    else:
        return '↑' if row['Effect'] > 0 else '↓'

table2['Effect_Direction'] = table2.apply(format_effect_direction, axis=1)

# Format effect estimate
def format_effect(row):
    if row['Model'] == 'Cox':
        return f"HR={row['Effect']:.3f}"
    else:
        return f"β={row['Effect']:.4f}"

table2['Effect_Estimate'] = table2.apply(format_effect, axis=1)

# Sort by P-value
table2 = table2.sort_values('P_Value')

# Filter for Tier 1 only
table2_tier1 = table2[table2['Tier1_SMR_Positive'] == True].copy()

print(f"  Total Tier 1 kidney-related rows: {len(table2_tier1)}")
print(f"    eGFR Slope: {len(table2_tier1[table2_tier1['Outcome'] == 'eGFR Slope'])}")
print(f"    Kidney Event: {len(table2_tier1[table2_tier1['Outcome'] == 'Kidney Event'])}")

# ============================================================================
# Step 5: Save to CSV
# ============================================================================
print("\n[5/5] Saving to CSV...")

# Select and reorder columns for final output
final_columns = [
    'Biomarker', 'Omics', 'Outcome', 'Effect_Direction',
    'Model', 'Effect_Estimate', 'P_Value', 'FDR_Q', 'N', 'N_Events',
    'Locus', 'Lead_SNP', 'PP_H4', 'N_Loci',
    'SMR_Effect', 'SMR_P', 'HEIDI_P', 'HEIDI_Status', 'Instrument_SNP',
    'Tier2_Assoc_FDR_Pass'
]

table2_final = table2_tier1[final_columns].copy()
table2_final.to_csv(OUTPUT_FILE, index=False)

print(f"\n✓ Saved to: {OUTPUT_FILE}")
print("=" * 70)

# Print summary
print("\nTable 2 Summary (first 15 rows):")
print("-" * 100)
print(table2_final[['Biomarker', 'Omics', 'Outcome', 'Effect_Estimate', 'P_Value', 'PP_H4', 'HEIDI_Status']].head(15).to_string())
print("-" * 100)
