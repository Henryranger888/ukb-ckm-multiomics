#!/usr/bin/env python3
"""
Append S21-S38 (Coloc + SMR/HEIDI) sheets to existing Supplementary Tables XLSX.
Each sheet = one trait-omic combination.
"""

import pandas as pd
from pathlib import Path
from openpyxl import load_workbook

INPUT_DIR = Path("/path/to/data/ukb_analysis/check_smr")
OUTPUT_FILE = Path("/path/to/data/ukb_analysis/Supplementary_Tables_Association.xlsx")

# S21-S38 mapping: (sheet_name, filename, description, omic_type)
SHEETS = [
    ("S21", "BMI_pGWAS.tsv",   "BMI – Proteomics (Coloc + SMR/HEIDI)",   "proteomics"),
    ("S22", "BMI_mGWAS.tsv",   "BMI – Metabolomics (Coloc + SMR/HEIDI)", "metabolomics"),
    ("S23", "HDL_pGWAS.tsv",   "HDL – Proteomics (Coloc + SMR/HEIDI)",   "proteomics"),
    ("S24", "HDL_mGWAS.tsv",   "HDL – Metabolomics (Coloc + SMR/HEIDI)", "metabolomics"),
    ("S25", "LDL_pGWAS.tsv",   "LDL – Proteomics (Coloc + SMR/HEIDI)",   "proteomics"),
    ("S26", "LDL_mGWAS.tsv",   "LDL – Metabolomics (Coloc + SMR/HEIDI)", "metabolomics"),
    ("S27", "TG_pGWAS.tsv",    "TG – Proteomics (Coloc + SMR/HEIDI)",    "proteomics"),
    ("S28", "TG_mGWAS.tsv",    "TG – Metabolomics (Coloc + SMR/HEIDI)",  "metabolomics"),
    ("S29", "SBP_pGWAS.tsv",   "SBP – Proteomics (Coloc + SMR/HEIDI)",   "proteomics"),
    ("S30", "SBP_mGWAS.tsv",   "SBP – Metabolomics (Coloc + SMR/HEIDI)", "metabolomics"),
    ("S31", "DBP_pGWAS.tsv",   "DBP – Proteomics (Coloc + SMR/HEIDI)",   "proteomics"),
    ("S32", "DBP_mGWAS.tsv",   "DBP – Metabolomics (Coloc + SMR/HEIDI)", "metabolomics"),
    ("S33", "eGFR_pGWAS.tsv",  "eGFR – Proteomics (Coloc + SMR/HEIDI)",  "proteomics"),
    ("S34", "eGFR_mGWAS.tsv",  "eGFR – Metabolomics (Coloc + SMR/HEIDI)","metabolomics"),
    ("S35", "CAD_pGWAS.tsv",   "CAD – Proteomics (Coloc + SMR/HEIDI)",   "proteomics"),
    ("S36", "CAD_mGWAS.tsv",   "CAD – Metabolomics (Coloc + SMR/HEIDI)", "metabolomics"),
    ("S37", "T2DM_pGWAS.tsv",  "T2DM – Proteomics (Coloc + SMR/HEIDI)", "proteomics"),
    ("S38", "T2DM_mGWAS.tsv",  "T2DM – Metabolomics (Coloc + SMR/HEIDI)","metabolomics"),
]


def process_smr_coloc(df, omic_type):
    """Process SMR/HEIDI/Coloc file into clean output."""
    # First column is Gene (pGWAS) or Metabolite (mGWAS)
    id_col_src = df.columns[0]  # "Gene" or "Metabolite"
    id_col_dst = "Protein" if omic_type == "proteomics" else "Metabolite"
    
    out = pd.DataFrame({
        id_col_dst:          df[id_col_src],
        'Chr':               df['Chr'],
        'Pos':               df['Pos'],
        'Lead SNP':          df['Coloc_Lead_SNP'],
        'Coloc PP.H4':       df['Coloc_PP.H4'],
        'SMR Beta':          df['SMR_b_SMR'],
        'SMR P-value':       df['SMR_p_SMR'],
        'HEIDI P-value':     df['SMR_p_HEIDI'],
    })
    return out


print("Appending S21-S38 to Supplementary Tables...")
print(f"Output: {OUTPUT_FILE}\n")

# Load existing workbook
wb = load_workbook(OUTPUT_FILE)

# Also update the Index sheet
index_rows = []

with pd.ExcelWriter(OUTPUT_FILE, engine="openpyxl", mode="a", if_sheet_exists="replace") as writer:
    for sheet_name, filename, description, omic_type in SHEETS:
        filepath = INPUT_DIR / filename
        df = pd.read_csv(filepath, sep="\t")
        
        out = process_smr_coloc(df, omic_type)
        out.to_excel(writer, sheet_name=sheet_name, index=False)
        
        index_rows.append({
            'Sheet': sheet_name,
            'Description': description,
            'N Features': len(out),
        })
        
        print(f"  {sheet_name}: {description} ({len(out):,} rows)")

# Now rebuild the full Index sheet
print("\nUpdating Index sheet...")
wb2 = load_workbook(OUTPUT_FILE)

# Read existing Index data (S1-S20)
existing_index = []
idx_ws = wb2["Index"]
headers = [cell.value for cell in idx_ws[1]]
for row in idx_ws.iter_rows(min_row=2, values_only=True):
    existing_index.append(dict(zip(headers, row)))

# Combine existing + new
all_index = existing_index + index_rows
index_df = pd.DataFrame(all_index)

# Write updated index
with pd.ExcelWriter(OUTPUT_FILE, engine="openpyxl", mode="a", if_sheet_exists="replace") as writer:
    index_df.to_excel(writer, sheet_name="Index", index=False)

# Move Index to first position
wb3 = load_workbook(OUTPUT_FILE)
wb3.move_sheet("Index", offset=-(len(wb3.sheetnames) - 1))
wb3.save(OUTPUT_FILE)

print(f"\n✓ Saved: {OUTPUT_FILE}")
print(f"  Total sheets: {len(wb3.sheetnames)} (Index + S1-S38)")
