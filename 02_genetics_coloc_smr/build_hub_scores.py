#!/usr/bin/env python3
"""
Rebuild Comprehensive Tables for Tier 2 from Ridge/Cox Penalized Results

Data sources:
- ridge_results/: Linear models (BMI, SBP, DBP, HDL, LDL, TG, eGFR_Slope, T2DM)
- cox_penalized_results/: Cox models (CAD, Kidney)

Output:
- comprehensive_summary/Comprehensive_Table_metabolomics.csv
- comprehensive_summary/Comprehensive_Table_proteomics.csv
- Tier 1/2/3 lists
"""

import pandas as pd
import numpy as np
from pathlib import Path

def benjamini_hochberg(pvalues, alpha=0.05):
    """Benjamini-Hochberg FDR correction using numpy only"""
    pvalues = np.asarray(pvalues)
    n = len(pvalues)
    if n == 0:
        return np.array([], dtype=bool)
    
    # Sort p-values and get original indices
    sorted_idx = np.argsort(pvalues)
    sorted_pvals = pvalues[sorted_idx]
    
    # Calculate BH critical values
    ranks = np.arange(1, n + 1)
    critical = ranks * alpha / n
    
    # Find which pass
    below_critical = sorted_pvals <= critical
    if not below_critical.any():
        return np.zeros(n, dtype=bool)
    
    # Find the largest rank where p <= critical
    max_rank = np.max(np.where(below_critical)[0]) + 1
    
    # All p-values with rank <= max_rank pass
    result = np.zeros(n, dtype=bool)
    result[sorted_idx[:max_rank]] = True
    return result

BASE_DIR = Path("/path/to/data/ukb_analysis")
RIDGE_DIR = BASE_DIR / "ridge_results"
COX_DIR = BASE_DIR / "cox_penalized_results"
SMR_DIR = BASE_DIR / "check_smr"
OUTPUT_DIR = BASE_DIR / "comprehensive_summary"

# Trait to file mapping
TRAIT_FILES = {
    # From ridge_results (linear models)
    'BMI': ('bmi_lm', 'beta'),
    'SBP': ('sbp_adjusted_lm', 'beta'),
    'DBP': ('dbp_adjusted_lm', 'beta'),
    'HDL': ('hdl_lm', 'beta'),
    'LDL': ('ldl_adjusted_lm', 'beta'),
    'TG': ('tg_lm', 'beta'),
    'eGFR_Slope': ('egfr_slope_lm', 'beta'),
    'T2DM': ('t2dm_cox', 'hr'),  # This is in ridge_results but is cox
    # From cox_penalized_results
    'CAD': ('cad_cox', 'hr'),
    'Kidney': ('kidney_cox', 'hr'),
}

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

def load_ridge_data(trait_prefix, omic_type, effect_type):
    """Load data from ridge_results - ALL models now in ridge_results including Cox models
    
    NOTE: As of Jan 2024, all Cox models (CAD, T2DM, Kidney) are in ridge_results/ 
    with corrected covariates:
    - CAD/T2DM: +smoking_status
    - Kidney: +smoking_status, +baseline_egfr, +uacr_mg_g_combined (KFRE)
    """
    # All results now in ridge_results
    fname = f"{trait_prefix}_{omic_type}_results.csv"
    fpath = RIDGE_DIR / fname
    
    if not fpath.exists():
        print(f"  Warning: {fpath} not found")
        return None
    
    df = pd.read_csv(fpath)
    
    # Standardize column names
    result = pd.DataFrame()
    result['Feature'] = df['feature']
    result['N'] = df['n_samples']
    result['P'] = df['p_value'].apply(parse_pvalue)
    
    if effect_type == 'hr' and 'hr' in df.columns:
        result['Effect'] = df['hr']
    elif 'beta' in df.columns:
        result['Effect'] = df['beta']
    elif 'coef' in df.columns:
        result['Effect'] = df['coef']
    else:
        result['Effect'] = np.nan
    
    return result

def build_comprehensive_table(omic_type):
    """Build comprehensive table for one omic type"""
    all_data = {}
    
    for trait, (prefix, effect_type) in TRAIT_FILES.items():
        print(f"  Loading {trait} ({prefix})...")
        df = load_ridge_data(prefix, omic_type, effect_type)
        if df is None:
            continue
        
        for _, row in df.iterrows():
            feat = row['Feature']
            if feat not in all_data:
                all_data[feat] = {'Feature': feat}
            
            # Use the effect column name based on trait
            if effect_type == 'hr':
                all_data[feat][f'{trait}_HR'] = row['Effect']
            else:
                all_data[feat][f'{trait}_Beta'] = row['Effect']
            all_data[feat][f'{trait}_P'] = row['P']
            all_data[feat][f'{trait}_N'] = row['N']
    
    result = pd.DataFrame(list(all_data.values()))
    return result

def load_smr_data():
    """Load SMR data for tier 1 filtering"""
    TRAITS = ["BMI", "CAD", "DBP", "HDL", "LDL", "SBP", "T2DM", "TG", "eGFR"]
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

def apply_fdr(pvalues, alpha=0.05):
    valid = ~np.isnan(pvalues)
    result = np.zeros(len(pvalues), dtype=bool)
    if valid.sum() > 0:
        fdr_pass = benjamini_hochberg(pvalues[valid], alpha=alpha)
        result[valid] = fdr_pass
    return result

def main():
    OUTPUT_DIR.mkdir(exist_ok=True)
    
    # Step 1: Build comprehensive tables
    print("=" * 60)
    print("STEP 1: Building Comprehensive Tables from Ridge/Cox Results")
    print("=" * 60)
    
    for omic in ['metabolomics', 'proteomics']:
        print(f"\nBuilding {omic} table...")
        df = build_comprehensive_table(omic)
        outpath = OUTPUT_DIR / f"Comprehensive_Table_{omic}.csv"
        df.to_csv(outpath, index=False)
        print(f"  Saved {len(df)} features to {outpath}")
        
        # Show available columns
        p_cols = [c for c in df.columns if c.endswith('_P')]
        print(f"  Traits with P-values: {p_cols}")
    
    # Step 2: Load SMR data
    print("\n" + "=" * 60)
    print("STEP 2: Loading SMR Data")
    print("=" * 60)
    smr_df = load_smr_data()
    print(f"Total SMR pairs: {len(smr_df)}")
    
    # Step 3: Load association data from rebuilt tables
    print("\n" + "=" * 60)
    print("STEP 3: Loading Association Data from Rebuilt Tables")
    print("=" * 60)
    
    assoc_data = {}
    kidney_data = {}  # Separate storage for Kidney p-values (used for eGFR)
    
    # Map SMR trait names to comprehensive table column prefixes
    trait_col_map = {
        'BMI': 'BMI', 'CAD': 'CAD', 'DBP': 'DBP', 'HDL': 'HDL',
        'LDL': 'LDL', 'SBP': 'SBP', 'T2DM': 'T2DM', 'TG': 'TG', 
        'eGFR': 'eGFR_Slope'  # SMR uses eGFR, table uses eGFR_Slope
    }
    
    for omic in ['metabolomics', 'proteomics']:
        fpath = OUTPUT_DIR / f"Comprehensive_Table_{omic}.csv"
        df = pd.read_csv(fpath)
        upper = (omic == 'proteomics')
        
        for trait, col in trait_col_map.items():
            p_col = f"{col}_P"
            if p_col in df.columns:
                for _, row in df.iterrows():
                    feat = str(row['Feature']).upper() if upper else str(row['Feature'])
                    assoc_data[(omic, trait, feat)] = parse_pvalue(row[p_col])
        
        # Also load Kidney p-values for eGFR features
        if 'Kidney_P' in df.columns:
            for _, row in df.iterrows():
                feat = str(row['Feature']).upper() if upper else str(row['Feature'])
                kidney_data[(omic, feat)] = parse_pvalue(row['Kidney_P'])
    
    print(f"  Loaded {len(assoc_data)} association p-values")
    print(f"  Loaded {len(kidney_data)} Kidney p-values for eGFR")
    
    # Match association p-values to SMR data
    smr_df['assoc_p'] = smr_df.apply(
        lambda r: assoc_data.get((r['omic_type'], r['trait'], 
                                  r['feature'].upper() if r['omic_type'] == 'proteomics' else r['feature']), 
                                 np.nan), axis=1)
    
    # Add kidney_p for eGFR features
    smr_df['kidney_p'] = smr_df.apply(
        lambda r: kidney_data.get((r['omic_type'], 
                                   r['feature'].upper() if r['omic_type'] == 'proteomics' else r['feature']), 
                                  np.nan) if r['trait'] == 'eGFR' else np.nan, axis=1)
    
    matched = smr_df['assoc_p'].notna().sum()
    print(f"  Matched {matched}/{len(smr_df)} SMR pairs to association data")
    
    # Step 4: Tier filtering
    print("\n" + "=" * 60)
    print("TIER 1: Coloc Positive (SMR)")
    print("  Proteomics: SMR p < 0.05")
    print("  Metabolomics: SMR p passes FDR < 0.05")
    print("=" * 60)
    
    prot_t1 = (smr_df['omic_type'] == 'proteomics') & (smr_df['best_smr_p'] < 0.05)
    meta_idx = smr_df['omic_type'] == 'metabolomics'
    meta_fdr = apply_fdr(smr_df.loc[meta_idx, 'best_smr_p'].values)
    smr_df['tier1'] = False
    smr_df.loc[prot_t1, 'tier1'] = True
    smr_df.loc[meta_idx, 'tier1'] = meta_fdr
    
    tier1 = smr_df[smr_df['tier1']].copy()
    print(f"Total: {len(tier1)} (M:{(tier1['omic_type']=='metabolomics').sum()}, P:{(tier1['omic_type']=='proteomics').sum()})")
    
    print("\n" + "=" * 60)
    print("TIER 2: + Association Study (FDR < 0.05)")
    print("  eGFR Proteomics: passes if EITHER eGFR_Slope OR Kidney passes FDR")
    print("  eGFR Metabolomics: passes if BOTH eGFR_Slope AND Kidney pass FDR")
    print("=" * 60)
    
    # Standard FDR for non-eGFR traits
    tier1['tier2_assoc'] = apply_fdr(tier1['assoc_p'].values)
    
    # For eGFR: also check Kidney FDR
    tier1['tier2_kidney'] = apply_fdr(tier1['kidney_p'].values)
    
    # Final Tier 2 logic:
    # - Non-eGFR traits: just use assoc FDR
    # - eGFR Proteomics: EITHER eGFR_Slope OR Kidney passes FDR
    # - eGFR Metabolomics: BOTH eGFR_Slope AND Kidney pass FDR
    is_egfr = tier1['trait'] == 'eGFR'
    is_prot = tier1['omic_type'] == 'proteomics'
    is_meta = tier1['omic_type'] == 'metabolomics'
    
    tier1['tier2'] = (
        (~is_egfr & tier1['tier2_assoc']) |  # Non-eGFR: standard assoc FDR
        (is_egfr & is_prot & (tier1['tier2_assoc'] | tier1['tier2_kidney'])) |  # eGFR prot: EITHER
        (is_egfr & is_meta & tier1['tier2_assoc'] & tier1['tier2_kidney'])  # eGFR meta: BOTH
    )
    
    tier2 = tier1[tier1['tier2']].copy()
    print(f"Total: {len(tier2)} (M:{(tier2['omic_type']=='metabolomics').sum()}, P:{(tier2['omic_type']=='proteomics').sum()})")
    
    # Show eGFR breakdown
    egfr_tier2 = tier2[tier2['trait'] == 'eGFR']
    egfr_prot = egfr_tier2[egfr_tier2['omic_type'] == 'proteomics']
    egfr_meta = egfr_tier2[egfr_tier2['omic_type'] == 'metabolomics']
    print(f"  eGFR Proteomics: {len(egfr_prot)} (EITHER logic)")
    print(f"  eGFR Metabolomics: {len(egfr_meta)} (BOTH logic)")
    
    # By trait
    print("\nTier 2 by trait:")
    for t in trait_col_map.keys():
        t2t = tier2[tier2['trait'] == t]
        if len(t2t) > 0:
            print(f"  {t}: {len(t2t)} (M:{(t2t['omic_type']=='metabolomics').sum()}, P:{(t2t['omic_type']=='proteomics').sum()})")
    
    print("\n" + "=" * 60)
    print("TIER 3: + SMR + HEIDI Pass (Causal Candidates)")
    print("  At least one locus passes BOTH SMR significance AND HEIDI")
    print("  Proteomics: HEIDI > 0.01, Metabolomics: HEIDI > 0.05")
    print("=" * 60)
    
    tier2['tier3'] = tier2['has_locus_pass_both']
    tier3 = tier2[tier2['tier3']].copy()
    print(f"Total: {len(tier3)} (M:{(tier3['omic_type']=='metabolomics').sum()}, P:{(tier3['omic_type']=='proteomics').sum()})")
    
    # By trait
    print("\nTier 3 by trait:")
    for t in trait_col_map.keys():
        t3t = tier3[tier3['trait'] == t]
        if len(t3t) > 0:
            print(f"  {t}: {len(t3t)} (M:{(t3t['omic_type']=='metabolomics').sum()}, P:{(t3t['omic_type']=='proteomics').sum()})")
    
    # Save tier lists
    tier1.to_csv(OUTPUT_DIR / "tier1_smr_positive.csv", index=False)
    tier2.to_csv(OUTPUT_DIR / "tier2_assoc_fdr.csv", index=False)
    tier3.to_csv(OUTPUT_DIR / "tier3_heidi_pass.csv", index=False)
    print(f"\nSaved tier lists to {OUTPUT_DIR}")
    
    # Print Tier 3 details
    print("\n" + "=" * 60)
    print("TIER 3 DETAILS")
    print("=" * 60)
    for omic in ['metabolomics', 'proteomics']:
        t3o = tier3[tier3['omic_type'] == omic].sort_values(['trait', 'pass_both_smr_p'])
        if len(t3o) > 0:
            print(f"\n{omic.upper()}:")
            for _, r in t3o.iterrows():
                print(f"  {r['trait']}: {r['feature']} (SMR={r['pass_both_smr_p']:.2e}, HEIDI={r['pass_both_heidi_p']:.3f}, Assoc={r['assoc_p']:.2e})")

if __name__ == "__main__":
    main()
