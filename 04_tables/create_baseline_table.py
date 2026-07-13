#!/usr/bin/env python3
"""
Create Comprehensive Baseline Characteristics Table v2
Generates a 2-column table (Proteomics post-QC, Metabolomics post-QC) with:
  A. Demographics (N, Age, Sex, Ancestry note)
  B. Key covariates (Smoking, eGFR, UACR, BMI, BP, Lipids)
  C. Medications (Lipid-lowering, BP, Diabetes)
  D. Kidney-specific baseline (eGFR categories, Albuminuria categories, prevalent kidney events)
  E. Follow-up and outcome counts (key for Cox interpretability)
  F. eGFR slope availability

Outputs:
  - baseline_characteristics_v2.csv (main table)
  - analysis_counts_block.csv (follow-up and event counts)
"""

import pandas as pd
import numpy as np
from pathlib import Path

# ========== PATHS ==========
ANALYSIS_DIR = Path("/path/to/data/ukb_analysis")
EXPORTS_DIR = Path("/path/to/data/ukb_downloads/extracted_parquet/exports")
WINSORIZED_DIR = ANALYSIS_DIR / "analysis_data_winsorized"
EGFR_SLOPE_FILE = ANALYSIS_DIR / "egfr_slope_no_gap.csv"

OUTPUT_TABLE = ANALYSIS_DIR / "baseline_characteristics_v2.csv"
OUTPUT_COUNTS = ANALYSIS_DIR / "analysis_counts_block.csv"

print("=" * 70)
print("Baseline Characteristics Table v2 - Comprehensive Version")
print("=" * 70)

# ========== STEP 1: Get participant IDs from post-QC analysis files ==========
print("\n[1/8] Loading participant IDs from post-QC analysis files...")

# Use BMI files as the reference for global cohort
metab_df = pd.read_csv(
    WINSORIZED_DIR / "metabolomics/bmi_lm_metabolomics.csv",
    usecols=['eid']
)
metab_eids = set(metab_df['eid'].unique())
print(f"  Metabolomics cohort (post-QC): {len(metab_eids):,}")

prot_df = pd.read_csv(
    WINSORIZED_DIR / "proteomics/bmi_lm_proteomics.csv",
    usecols=['eid']
)
prot_eids = set(prot_df['eid'].unique())
print(f"  Proteomics cohort (post-QC): {len(prot_eids):,}")

all_eids = metab_eids.union(prot_eids)

# ========== STEP 2: Load all baseline phenotype data ==========
print("\n[2/8] Loading baseline phenotype data...")

# Demographics
demo_df = pd.read_csv(EXPORTS_DIR / "ukb_base_demographics.csv")
demo_df = demo_df[demo_df['eid'].isin(all_eids)]
print(f"  Demographics: {len(demo_df):,}")

# Disease flags (comprehensive file with all baseline flags)
disease_df = pd.read_csv(EXPORTS_DIR / "ukb_disease_flags.csv")
disease_df = disease_df[disease_df['eid'].isin(all_eids)]
print(f"  Disease flags: {len(disease_df):,}")

# BMI
bmi_df = pd.read_csv(EXPORTS_DIR / "ukb_bmi.csv", usecols=['eid', 'bmi_baseline'])
bmi_df = bmi_df[bmi_df['eid'].isin(all_eids)]

# Blood pressure
sbp_df = pd.read_csv(EXPORTS_DIR / "ukb_sbp.csv", usecols=['eid', 'sbp_baseline'])
sbp_df = sbp_df[sbp_df['eid'].isin(all_eids)]
dbp_df = pd.read_csv(EXPORTS_DIR / "ukb_dbp.csv", usecols=['eid', 'dbp_baseline'])
dbp_df = dbp_df[dbp_df['eid'].isin(all_eids)]

# Lipids
ldl_df = pd.read_csv(EXPORTS_DIR / "ukb_ldl.csv", usecols=['eid', 'ldl_baseline'])
ldl_df = ldl_df[ldl_df['eid'].isin(all_eids)]
hdl_df = pd.read_csv(EXPORTS_DIR / "ukb_hdl.csv", usecols=['eid', 'hdl_baseline'])
hdl_df = hdl_df[hdl_df['eid'].isin(all_eids)]
tg_df = pd.read_csv(EXPORTS_DIR / "ukb_tg.csv", usecols=['eid', 'tg_baseline'])
tg_df = tg_df[tg_df['eid'].isin(all_eids)]

# UACR
uacr_df = pd.read_csv(EXPORTS_DIR / "ukb_uacr.csv", usecols=['eid', 'uacr_mg_g_i0'])
uacr_df = uacr_df[uacr_df['eid'].isin(all_eids)]
uacr_df = uacr_df.rename(columns={'uacr_mg_g_i0': 'uacr_baseline'})

# eGFR slope data (for slope availability)
egfr_slope_df = pd.read_csv(EGFR_SLOPE_FILE, usecols=['eid', 'baseline_egfr', 'years_between'])
egfr_slope_df = egfr_slope_df[egfr_slope_df['eid'].isin(all_eids)]
print(f"  eGFR slope (No-Gap): {len(egfr_slope_df):,} participants with slope")

# Ethnicity data
ethnicity_df = pd.read_csv(EXPORTS_DIR / "ukb_ethnicity.csv", usecols=['eid', 'is_european'])
ethnicity_df = ethnicity_df[ethnicity_df['eid'].isin(all_eids)]
print(f"  Ethnicity: {len(ethnicity_df):,}")

# Survival/follow-up data
survival_df = pd.read_csv(EXPORTS_DIR / "ukb_survival.csv", usecols=['eid', 'followup_years'])
survival_df = survival_df[survival_df['eid'].isin(all_eids)]
print(f"  Survival/follow-up: {len(survival_df):,}")

print("  Phenotype files loaded successfully.")

# ========== STEP 3: Merge all data ==========
print("\n[3/8] Merging datasets...")

# Start with demographics (include hba1c)
merged = demo_df[['eid', 'sex', 'age_at_baseline', 'smoking_status', 'hba1c_i0']].copy()

# Add disease flags and medications
merged = merged.merge(
    disease_df[['eid', 'baseline_egfr', 'baseline_cad', 'baseline_t2dm', 
                'baseline_lipid_lowering_drug', 'baseline_bp_lowering_drug', 
                'baseline_dm_drug', 'baseline_kidney_event', 'baseline_egfr_lt15']],
    on='eid', how='left'
)

# Add clinical measures
merged = merged.merge(bmi_df, on='eid', how='left')
merged = merged.merge(sbp_df, on='eid', how='left')
merged = merged.merge(dbp_df, on='eid', how='left')
merged = merged.merge(ldl_df, on='eid', how='left')
merged = merged.merge(hdl_df, on='eid', how='left')
merged = merged.merge(tg_df, on='eid', how='left')
merged = merged.merge(uacr_df, on='eid', how='left')

# Add ethnicity
merged = merged.merge(ethnicity_df, on='eid', how='left')

# Add follow-up years
merged = merged.merge(survival_df, on='eid', how='left')

# Add eGFR slope availability
slope_avail = egfr_slope_df[['eid', 'years_between']].copy()
slope_avail['has_slope'] = 1
merged = merged.merge(slope_avail, on='eid', how='left')
merged['has_slope'] = merged['has_slope'].fillna(0).astype(int)

print(f"  Merged dataset: {len(merged):,} rows, {len(merged.columns)} columns")

# ========== STEP 4: Split into cohorts ==========
print("\n[4/8] Splitting into cohorts...")

metab = merged[merged['eid'].isin(metab_eids)].copy()
prot = merged[merged['eid'].isin(prot_eids)].copy()
print(f"  Metabolomics: {len(metab):,}")
print(f"  Proteomics: {len(prot):,}")

# ========== STEP 5: Define helper functions ==========

def fmt_mean_sd(series, decimals=1):
    """Mean (SD) for symmetric distributions"""
    n = series.notna().sum()
    if n == 0:
        return "—"
    mean = series.mean()
    std = series.std()
    return f"{mean:.{decimals}f} ({std:.{decimals}f})"

def fmt_median_iqr(series, decimals=1):
    """Median [IQR] for skewed distributions"""
    n = series.notna().sum()
    if n == 0:
        return "—"
    median = series.median()
    q25 = series.quantile(0.25)
    q75 = series.quantile(0.75)
    return f"{median:.{decimals}f} [{q25:.{decimals}f}–{q75:.{decimals}f}]"

def fmt_n_pct(series, positive_value=1):
    """N (%) for categorical variables"""
    n = series.notna().sum()
    if n == 0:
        return "—"
    n_pos = (series == positive_value).sum()
    pct = 100 * n_pos / n
    return f"{n_pos:,} ({pct:.1f}%)"

def fmt_cat_breakdown(series, categories, labels):
    """Breakdown of categorical variable"""
    n = series.notna().sum()
    results = []
    for cat, label in zip(categories, labels):
        nc = (series == cat).sum()
        pct = 100 * nc / n if n > 0 else 0
        results.append((label, f"{nc:,} ({pct:.1f}%)"))
    return results

# ========== STEP 6: Calculate statistics for each cohort ==========
print("\n[5/8] Computing baseline characteristics...")

def calc_stats(df, cohort_name):
    """Calculate all baseline characteristics"""
    stats = []
    n_total = len(df)
    
    # === A. DEMOGRAPHICS ===
    stats.append(("N", f"{n_total:,}"))
    
    # Follow-up years (from survival data)
    fu_valid = df[df['followup_years'] > 0]['followup_years']
    if len(fu_valid) > 0:
        stats.append(("Follow-up, years (median [IQR])", fmt_median_iqr(fu_valid)))
    else:
        stats.append(("Follow-up, years (median [IQR])", "—"))
    
    stats.append(("Age, years (mean ± SD)", fmt_mean_sd(df['age_at_baseline'])))
    # Sex: 0=Female in UKB
    n_female = (df['sex'] == 0).sum()
    pct_female = 100 * n_female / n_total
    stats.append(("Female sex, n (%)", f"{n_female:,} ({pct_female:.1f}%)"))
    
    # European ancestry
    n_eur = (df['is_european'] == 1).sum()
    n_eur_valid = df['is_european'].notna().sum()
    pct_eur = 100 * n_eur / n_eur_valid if n_eur_valid > 0 else 0
    stats.append(("European ancestry, n (%)", f"{n_eur:,} ({pct_eur:.1f}%)"))
    stats.append(("Genetic ancestry*", "Adjusted for PCs 1-10"))
    
    # === B. KEY COVARIATES ===
    # Smoking
    stats.append(("Smoking status", ""))
    for cat, label in [(0, "  Never"), (1, "  Former"), (2, "  Current")]:
        n_cat = (df['smoking_status'] == cat).sum()
        n_valid = df['smoking_status'].notna().sum()
        pct = 100 * n_cat / n_valid if n_valid > 0 else 0
        stats.append((label, f"{n_cat:,} ({pct:.1f}%)"))
    
    stats.append(("Baseline eGFR, mL/min/1.73m² (mean ± SD)", fmt_mean_sd(df['baseline_egfr'])))
    stats.append(("Baseline UACR, mg/g (median [IQR])", fmt_median_iqr(df['uacr_baseline'])))
    stats.append(("BMI, kg/m² (mean ± SD)", fmt_mean_sd(df['bmi_baseline'])))
    stats.append(("SBP, mmHg (mean ± SD)‡", fmt_mean_sd(df['sbp_baseline'])))
    stats.append(("DBP, mmHg (mean ± SD)‡", fmt_mean_sd(df['dbp_baseline'])))
    stats.append(("LDL-C, mmol/L (mean ± SD)§", fmt_mean_sd(df['ldl_baseline'])))
    stats.append(("HDL-C, mmol/L (mean ± SD)", fmt_mean_sd(df['hdl_baseline'])))
    stats.append(("Triglycerides, mmol/L (median [IQR])", fmt_median_iqr(df['tg_baseline'])))
    # HbA1c: convert from mmol/mol (SI) to % (NGSP/DCCT) using formula: % = (mmol/mol × 0.0915) + 2.15
    hba1c_pct = (df['hba1c_i0'] * 0.0915) + 2.15
    stats.append(("HbA1c, % (mean ± SD)", fmt_mean_sd(hba1c_pct)))
    
    # === C. MEDICATIONS ===
    stats.append(("Lipid-lowering medication, n (%)", fmt_n_pct(df['baseline_lipid_lowering_drug'])))
    stats.append(("Blood pressure medication, n (%)", fmt_n_pct(df['baseline_bp_lowering_drug'])))
    stats.append(("Diabetes medication, n (%)", fmt_n_pct(df['baseline_dm_drug'])))
    
    # === D. KIDNEY-SPECIFIC BASELINE ===
    egfr = df['baseline_egfr']
    n_egfr = egfr.notna().sum()
    stats.append(("eGFR category", ""))
    
    # G1 ≥90, G2 60-89, G3a 45-59, G3b 30-44, G4 15-29, G5 <15
    egfr_cats = [
        (egfr >= 90, "  ≥90 (G1)"),
        ((egfr >= 60) & (egfr < 90), "  60–89 (G2)"),
        ((egfr >= 45) & (egfr < 60), "  45–59 (G3a)"),
        ((egfr >= 30) & (egfr < 45), "  30–44 (G3b)"),
        ((egfr >= 15) & (egfr < 30), "  15–29 (G4)"),
        (egfr < 15, "  <15 (G5)")
    ]
    for cond, label in egfr_cats:
        nc = cond.sum()
        pct = 100 * nc / n_egfr if n_egfr > 0 else 0
        stats.append((label, f"{nc:,} ({pct:.1f}%)"))
    
    # Albuminuria categories (A1 <30, A2 30-300, A3 >300 mg/g)
    uacr = df['uacr_baseline']
    n_uacr = uacr.notna().sum()
    stats.append(("Albuminuria category", ""))
    alb_cats = [
        (uacr < 30, "  A1 (normal, <30 mg/g)"),
        ((uacr >= 30) & (uacr < 300), "  A2 (moderate, 30–300 mg/g)"),
        (uacr >= 300, "  A3 (severe, ≥300 mg/g)")
    ]
    for cond, label in alb_cats:
        nc = cond.sum()
        pct = 100 * nc / n_uacr if n_uacr > 0 else 0
        stats.append((label, f"{nc:,} ({pct:.1f}%)"))
    
    # Prevalent disease at baseline
    stats.append(("Prevalent kidney failure at baseline, n (%)", fmt_n_pct(df['baseline_egfr_lt15'])))
    stats.append(("Prevalent CKD/kidney event at baseline, n (%)", fmt_n_pct(df['baseline_kidney_event'])))
    stats.append(("Prevalent CAD at baseline, n (%)", fmt_n_pct(df['baseline_cad'])))
    stats.append(("Prevalent T2DM at baseline, n (%)", fmt_n_pct(df['baseline_t2dm'])))
    
    # === F. eGFR SLOPE AVAILABILITY ===
    n_slope = (df['has_slope'] == 1).sum()
    slope_pct = 100 * n_slope / n_total
    stats.append(("Participants with eGFR slope estimate, n (%)", f"{n_slope:,} ({slope_pct:.1f}%)"))
    
    # Time between creatinine measures for those with slope
    slope_subset = df[df['has_slope'] == 1]['years_between']
    if len(slope_subset) > 0:
        stats.append(("  Time between measures, years (median [IQR])", fmt_median_iqr(slope_subset)))
    else:
        stats.append(("  Time between measures, years (median [IQR])", "—"))
    
    return stats

metab_stats = calc_stats(metab, "Metabolomics")
prot_stats = calc_stats(prot, "Proteomics")

# ========== STEP 7: Build comparison table ==========
print("\n[6/8] Building comparison table...")

comparison_rows = []
for (m_var, m_val), (p_var, p_val) in zip(metab_stats, prot_stats):
    comparison_rows.append({
        'Characteristic': m_var,
        'Proteomics (post-QC)': p_val,
        'Metabolomics (post-QC)': m_val
    })

comparison_df = pd.DataFrame(comparison_rows)

# ========== STEP 8: Calculate follow-up and event counts ==========
print("\n[7/8] Calculating follow-up and outcome event counts...")

# Load survival data for follow-up times
survival_df = pd.read_csv(EXPORTS_DIR / "ukb_survival.csv")
survival_df = survival_df[survival_df['eid'].isin(all_eids)]

# Load specific incidence files for event counts
kidney_inc = pd.read_csv(EXPORTS_DIR / "ukb_kidney_incidence.csv")
kidney_inc = kidney_inc[kidney_inc['eid'].isin(all_eids)]

cad_inc = pd.read_csv(EXPORTS_DIR / "ukb_cad_incidence.csv")
cad_inc = cad_inc[cad_inc['eid'].isin(all_eids)]

t2dm_inc = pd.read_csv(EXPORTS_DIR / "ukb_t2dm_incidence.csv")
t2dm_inc = t2dm_inc[t2dm_inc['eid'].isin(all_eids)]

# Get N from Cox analysis files (these represent at-risk populations after exclusions)
def get_cox_n_events(file_path, eid_set):
    """Load Cox file and count participants and events"""
    # Read eid and event columns for full count
    df_full = pd.read_csv(file_path, usecols=['eid', 'event'])
    df_full = df_full[df_full['eid'].isin(eid_set)]
    n_at_risk = len(df_full)
    n_events = (df_full['event'] == 1).sum()
    return n_at_risk, n_events

def get_followup_time_from_survival(survival_df, eid_set):
    """Get median follow-up time from survival file"""
    df = survival_df[survival_df['eid'].isin(eid_set)]
    if len(df) > 0:
        # Use followup_years column, filter to those with actual follow-up
        valid_fu = df[df['followup_years'] > 0]['followup_years']
        if len(valid_fu) > 0:
            return valid_fu.median()
    return np.nan

# Calculate counts for each endpoint
counts_data = []

# Kidney events
print("  Processing kidney outcomes...")
try:
    prot_kidney_n, prot_kidney_events = get_cox_n_events(
        WINSORIZED_DIR / "proteomics/kidney_cox_proteomics.csv", prot_eids)
    metab_kidney_n, metab_kidney_events = get_cox_n_events(
        WINSORIZED_DIR / "metabolomics/kidney_cox_metabolomics.csv", metab_eids)
    # Get follow-up time from survival file for Cox analysis participants
    prot_kidney_fu = get_followup_time_from_survival(survival_df, prot_eids)
    metab_kidney_fu = get_followup_time_from_survival(survival_df, metab_eids)
    counts_data.append({
        'Endpoint': 'Incident kidney event',
        'Proteomics N at risk': f"{prot_kidney_n:,}",
        'Proteomics N events': f"{prot_kidney_events:,}",
        'Proteomics Median FU (yrs)': f"{prot_kidney_fu:.1f}" if not np.isnan(prot_kidney_fu) else "—",
        'Metabolomics N at risk': f"{metab_kidney_n:,}",
        'Metabolomics N events': f"{metab_kidney_events:,}",
        'Metabolomics Median FU (yrs)': f"{metab_kidney_fu:.1f}" if not np.isnan(metab_kidney_fu) else "—"
    })
except Exception as e:
    print(f"    Warning: Could not process kidney: {e}")

# CAD events
print("  Processing CAD outcomes...")
try:
    prot_cad_n, prot_cad_events = get_cox_n_events(
        WINSORIZED_DIR / "proteomics/cad_cox_proteomics.csv", prot_eids)
    metab_cad_n, metab_cad_events = get_cox_n_events(
        WINSORIZED_DIR / "metabolomics/cad_cox_metabolomics.csv", metab_eids)
    prot_cad_fu = get_followup_time_from_survival(survival_df, prot_eids)
    metab_cad_fu = get_followup_time_from_survival(survival_df, metab_eids)
    counts_data.append({
        'Endpoint': 'Incident CAD',
        'Proteomics N at risk': f"{prot_cad_n:,}",
        'Proteomics N events': f"{prot_cad_events:,}",
        'Proteomics Median FU (yrs)': f"{prot_cad_fu:.1f}" if not np.isnan(prot_cad_fu) else "—",
        'Metabolomics N at risk': f"{metab_cad_n:,}",
        'Metabolomics N events': f"{metab_cad_events:,}",
        'Metabolomics Median FU (yrs)': f"{metab_cad_fu:.1f}" if not np.isnan(metab_cad_fu) else "—"
    })
except Exception as e:
    print(f"    Warning: Could not process CAD: {e}")

# T2DM events
print("  Processing T2DM outcomes...")
try:
    prot_t2dm_n, prot_t2dm_events = get_cox_n_events(
        WINSORIZED_DIR / "proteomics/t2dm_cox_proteomics.csv", prot_eids)
    metab_t2dm_n, metab_t2dm_events = get_cox_n_events(
        WINSORIZED_DIR / "metabolomics/t2dm_cox_metabolomics.csv", metab_eids)
    prot_t2dm_fu = get_followup_time_from_survival(survival_df, prot_eids)
    metab_t2dm_fu = get_followup_time_from_survival(survival_df, metab_eids)
    counts_data.append({
        'Endpoint': 'Incident T2DM',
        'Proteomics N at risk': f"{prot_t2dm_n:,}",
        'Proteomics N events': f"{prot_t2dm_events:,}",
        'Proteomics Median FU (yrs)': f"{prot_t2dm_fu:.1f}" if not np.isnan(prot_t2dm_fu) else "—",
        'Metabolomics N at risk': f"{metab_t2dm_n:,}",
        'Metabolomics N events': f"{metab_t2dm_events:,}",
        'Metabolomics Median FU (yrs)': f"{metab_t2dm_fu:.1f}" if not np.isnan(metab_t2dm_fu) else "—"
    })
except Exception as e:
    print(f"    Warning: Could not process T2DM: {e}")

# eGFR slope - count from slope analysis files
print("  Processing eGFR slope...")
try:
    prot_slope_df = pd.read_csv(
        WINSORIZED_DIR / "proteomics/egfr_slope_lm_proteomics.csv", usecols=['eid'])
    prot_slope_n = len(prot_slope_df[prot_slope_df['eid'].isin(prot_eids)])
    
    metab_slope_df = pd.read_csv(
        WINSORIZED_DIR / "metabolomics/egfr_slope_lm_metabolomics.csv", usecols=['eid'])
    metab_slope_n = len(metab_slope_df[metab_slope_df['eid'].isin(metab_eids)])
    
    # Get median years between for slope participants
    slope_data = pd.read_csv(EGFR_SLOPE_FILE, usecols=['eid', 'years_between'])
    prot_slope_yrs = slope_data[slope_data['eid'].isin(prot_eids)]['years_between'].median()
    metab_slope_yrs = slope_data[slope_data['eid'].isin(metab_eids)]['years_between'].median()
    
    counts_data.append({
        'Endpoint': 'eGFR slope (≥3 year span)',
        'Proteomics N at risk': f"{prot_slope_n:,}",
        'Proteomics N events': "—",
        'Proteomics Median FU (yrs)': f"{prot_slope_yrs:.1f}" if not np.isnan(prot_slope_yrs) else "—",
        'Metabolomics N at risk': f"{metab_slope_n:,}",
        'Metabolomics N events': "—",
        'Metabolomics Median FU (yrs)': f"{metab_slope_yrs:.1f}" if not np.isnan(metab_slope_yrs) else "—"
    })
except Exception as e:
    print(f"    Warning: Could not process eGFR slope: {e}")

counts_df = pd.DataFrame(counts_data)

# ========== STEP 9: Save outputs ==========
print("\n[8/8] Saving outputs...")

comparison_df.to_csv(OUTPUT_TABLE, index=False)
print(f"  ✓ Main table: {OUTPUT_TABLE}")

counts_df.to_csv(OUTPUT_COUNTS, index=False)
print(f"  ✓ Counts block: {OUTPUT_COUNTS}")

# ========== PRINT SUMMARY ==========
print("\n" + "=" * 70)
print("BASELINE CHARACTERISTICS TABLE (Option A Format)")
print("=" * 70)
print(f"\n{'Characteristic':<50} {'Proteomics':>15} {'Metabolomics':>15}")
print("-" * 80)
for _, row in comparison_df.iterrows():
    char = row['Characteristic']
    prot = row['Proteomics (post-QC)']
    met = row['Metabolomics (post-QC)']
    if char and not char.startswith("  "):
        print(f"{char:<50} {str(prot):>15} {str(met):>15}")
    else:
        print(f"{char:<50} {str(prot):>15} {str(met):>15}")

print("\n" + "-" * 80)
print("\nFOOTNOTES:")
print("* Analyses adjusted for first 10 genetic principal components")
print("† UK Biobank participants are predominantly of European ancestry")
print("‡ SBP/DBP shown are raw values; treatment-corrected values (+15/+10 mmHg) used in analyses")
print("§ LDL-C adjusted for statin use (if applicable) in analyses")
print()

print("\nANALYSIS COUNTS BLOCK:")
print("-" * 100)
if len(counts_df) > 0:
    print(counts_df.to_string(index=False))
else:
    print("  (No count data available)")

print("\n" + "=" * 70)
print("✓ Done!")
