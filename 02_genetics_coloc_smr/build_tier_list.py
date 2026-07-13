#!/usr/bin/env python3
"""
Omic-Trait Tier List Analysis - FINAL VERSION

For Tier 3: A feature passes if it has AT LEAST ONE LOCUS that passes 
BOTH SMR AND HEIDI at that same locus.

Tier 1: SMR positive
  - Proteomics: any locus with SMR p < 0.05
  - Metabolomics: any locus with SMR p passing FDR

Tier 2: Also pass association study FDR

Tier 3: Also has at least one locus passing BOTH SMR and HEIDI
  - Metabolomics: same locus with SMR pass AND HEIDI p > 0.05
  - Proteomics: same locus with SMR pass AND HEIDI p > 0.01
"""

import pandas as pd
import numpy as np
from pathlib import Path
from statsmodels.stats.multitest import multipletests

SMR_DIR = Path("/path/to/data/ukb_analysis/check_smr")
COMP_DIR = Path("/path/to/data/ukb_analysis/comprehensive_summary")
TRAITS = ["BMI", "CAD", "DBP", "HDL", "LDL", "SBP", "T2DM", "TG", "eGFR"]

def parse_pvalue(val):
    if pd.isna(val):
        return np.nan
    val_str = str(val).strip()
    if val_str.startswith('<'):
        return 1e-300
    try:
        return float(val_str)
    except:
        return np.nan

def load_smr_data():
    """Load SMR data - check for loci passing BOTH SMR and HEIDI"""
    all_data = []
    
    for trait in TRAITS:
        # Metabolomics
        mfile = SMR_DIR / f"{trait}_mGWAS.tsv"
        if mfile.exists():
            df = pd.read_csv(mfile, sep='\t')
            if 'Metabolite' in df.columns:
                df_success = df[df['SMR_Status'] == 'SUCCESS'].copy()
                if len(df_success) > 0:
                    df_success['smr_p'] = df_success['SMR_p_SMR'].apply(parse_pvalue)
                    df_success['heidi_p'] = df_success['SMR_p_HEIDI'].apply(parse_pvalue)
                    
                    for met in df_success['Metabolite'].unique():
                        met_rows = df_success[df_success['Metabolite'] == met]
                        best_smr_p = met_rows['smr_p'].min()
                        
                        # Check if ANY locus passes BOTH SMR and HEIDI > 0.05
                        pass_both = met_rows[met_rows['heidi_p'] > 0.05]
                        has_pass_both = len(pass_both) > 0
                        if has_pass_both:
                            best_both_row = pass_both.loc[pass_both['smr_p'].idxmin()]
                            best_both_smr = best_both_row['smr_p']
                            best_both_heidi = best_both_row['heidi_p']
                        else:
                            best_both_smr = np.nan
                            best_both_heidi = np.nan
                        
                        all_data.append({
                            'omic_type': 'metabolomics',
                            'trait': trait,
                            'feature': met,
                            'best_smr_p': best_smr_p,
                            'has_locus_pass_both': has_pass_both,
                            'pass_both_smr_p': best_both_smr,
                            'pass_both_heidi_p': best_both_heidi,
                            'n_loci': len(met_rows)
                        })
        
        # Proteomics
        pfile = SMR_DIR / f"{trait}_pGWAS.tsv"
        if pfile.exists():
            df = pd.read_csv(pfile, sep='\t')
            if 'Gene' in df.columns:
                df_success = df[df['SMR_Status'] == 'SUCCESS'].copy()
                if len(df_success) > 0:
                    df_success['smr_p'] = df_success['SMR_p_SMR'].apply(parse_pvalue)
                    df_success['heidi_p'] = df_success['SMR_p_HEIDI'].apply(parse_pvalue)
                    
                    for gene in df_success['Gene'].unique():
                        gene_rows = df_success[df_success['Gene'] == gene]
                        best_smr_p = gene_rows['smr_p'].min()
                        
                        # For proteomics: HEIDI > 0.01
                        pass_both = gene_rows[gene_rows['heidi_p'] > 0.01]
                        has_pass_both = len(pass_both) > 0
                        if has_pass_both:
                            best_both_row = pass_both.loc[pass_both['smr_p'].idxmin()]
                            best_both_smr = best_both_row['smr_p']
                            best_both_heidi = best_both_row['heidi_p']
                        else:
                            best_both_smr = np.nan
                            best_both_heidi = np.nan
                        
                        all_data.append({
                            'omic_type': 'proteomics',
                            'trait': trait,
                            'feature': gene,
                            'best_smr_p': best_smr_p,
                            'has_locus_pass_both': has_pass_both,
                            'pass_both_smr_p': best_both_smr,
                            'pass_both_heidi_p': best_both_heidi,
                            'n_loci': len(gene_rows)
                        })
    
    return pd.DataFrame(all_data)

def load_association_data():
    """Load association p-values - for eGFR, use minimum of eGFR_Slope and Kidney p-values"""
    assoc_data = {}
    trait_col_map = {
        'BMI': 'BMI', 'CAD': 'CAD', 'DBP': 'DBP', 'HDL': 'HDL',
        'LDL': 'LDL', 'SBP': 'SBP', 'T2DM': 'T2DM', 'TG': 'TG', 'eGFR': 'eGFR_Slope'
    }
    
    for omic, file, upper in [('metabolomics', 'Comprehensive_Table_metabolomics.csv', False),
                               ('proteomics', 'Comprehensive_Table_proteomics.csv', True)]:
        fpath = COMP_DIR / file
        if fpath.exists():
            df = pd.read_csv(fpath)
            for trait, col in trait_col_map.items():
                p_col = f"{col}_P"
                if p_col in df.columns:
                    for _, row in df.iterrows():
                        feat = row['Feature'].upper() if upper else row['Feature']
                        p_val = parse_pvalue(row[p_col])
                        
                        # For eGFR trait, also check Kidney_P and use minimum
                        if trait == 'eGFR' and 'Kidney_P' in df.columns:
                            kidney_p = parse_pvalue(row['Kidney_P'])
                            if not np.isnan(kidney_p):
                                if np.isnan(p_val):
                                    p_val = kidney_p
                                else:
                                    p_val = min(p_val, kidney_p)
                        
                        assoc_data[(omic, trait, feat)] = p_val
    return assoc_data

def apply_fdr(pvalues, alpha=0.05):
    valid = ~np.isnan(pvalues)
    result = np.zeros(len(pvalues), dtype=bool)
    if valid.sum() > 0:
        reject, _, _, _ = multipletests(pvalues[valid], alpha=alpha, method='fdr_bh')
        result[valid] = reject
    return result

def main():
    print("Loading SMR data...")
    smr_df = load_smr_data()
    print(f"  Total pairs: {len(smr_df)}")
    
    print("Loading association data...")
    assoc_data = load_association_data()
    smr_df['assoc_p'] = smr_df.apply(
        lambda r: assoc_data.get((r['omic_type'], r['trait'], r['feature']), np.nan), axis=1)
    
    # TIER 1: SMR Positive
    print("\n" + "="*50)
    print("TIER 1: SMR Positive")
    prot_t1 = (smr_df['omic_type'] == 'proteomics') & (smr_df['best_smr_p'] < 0.05)
    meta_idx = smr_df['omic_type'] == 'metabolomics'
    meta_fdr = apply_fdr(smr_df.loc[meta_idx, 'best_smr_p'].values)
    smr_df['tier1'] = False
    smr_df.loc[prot_t1, 'tier1'] = True
    smr_df.loc[meta_idx, 'tier1'] = meta_fdr
    
    tier1 = smr_df[smr_df['tier1']].copy()
    print(f"  Total: {len(tier1)} (M:{(tier1['omic_type']=='metabolomics').sum()}, P:{(tier1['omic_type']=='proteomics').sum()})")
    
    # TIER 2: Association FDR (applied PER-TRAIT for each omic type)
    print("\n" + "="*50)
    print("TIER 2: + Association FDR (per trait, per omic)")
    tier1['tier2'] = False
    for omic in ['proteomics', 'metabolomics']:
        for trait in TRAITS:
            mask = (tier1['omic_type'] == omic) & (tier1['trait'] == trait)
            if mask.sum() > 0:
                tier1.loc[mask, 'tier2'] = apply_fdr(tier1.loc[mask, 'assoc_p'].values)
    tier2 = tier1[tier1['tier2']].copy()
    print(f"  Total: {len(tier2)} (M:{(tier2['omic_type']=='metabolomics').sum()}, P:{(tier2['omic_type']=='proteomics').sum()})")
    
    # TIER 3: Has locus passing BOTH SMR and HEIDI
    print("\n" + "="*50)
    print("TIER 3: + Same locus passes both SMR & HEIDI")
    tier2['tier3'] = tier2['has_locus_pass_both']
    tier3 = tier2[tier2['tier3']].copy()
    print(f"  Total: {len(tier3)} (M:{(tier3['omic_type']=='metabolomics').sum()}, P:{(tier3['omic_type']=='proteomics').sum()})")
    
    # By trait
    print("\n" + "="*50)
    print("TIER 3 BY TRAIT")
    for t in TRAITS:
        t3t = tier3[tier3['trait'] == t]
        if len(t3t) > 0:
            print(f"  {t}: {len(t3t)} (M:{(t3t['omic_type']=='metabolomics').sum()}, P:{(t3t['omic_type']=='proteomics').sum()})")
    
    # Detailed list
    print("\n" + "="*50)
    print("TIER 3 DETAILS")
    for omic in ['metabolomics', 'proteomics']:
        t3o = tier3[tier3['omic_type'] == omic].sort_values(['trait', 'pass_both_smr_p'])
        if len(t3o) > 0:
            print(f"\n{omic.upper()}:")
            for _, r in t3o.iterrows():
                print(f"  {r['trait']}: {r['feature']} (SMR={r['pass_both_smr_p']:.2e}, HEIDI={r['pass_both_heidi_p']:.3f}, Assoc={r['assoc_p']:.2e})")
    
    # Save
    tier1.to_csv(COMP_DIR / "tier1_smr_positive.csv", index=False)
    tier2.to_csv(COMP_DIR / "tier2_assoc_fdr.csv", index=False)
    tier3.to_csv(COMP_DIR / "tier3_heidi_pass.csv", index=False)
    print(f"\nSaved to {COMP_DIR}")

if __name__ == "__main__":
    main()
