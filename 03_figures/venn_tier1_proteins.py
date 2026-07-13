#!/usr/bin/env python3
"""
Venn diagram of Tier 1 proteins grouped by:
  Kidney, Blood Pressure, Lipid
"""

import pandas as pd
import matplotlib.pyplot as plt
from matplotlib_venn import venn3

tier = pd.read_csv('/path/to/data/ukb_analysis/comprehensive_summary/tier3_heidi_pass.csv')
prot = tier[tier['omic_type'] == 'proteomics'].copy()
prot['feature'] = prot['feature'].str.upper()

domain_map = {
    'Kidney':         ['eGFR'],
    'Blood Pressure': ['SBP', 'DBP'],
    'Lipid':          ['HDL', 'LDL', 'TG'],
}

domain_proteins = {}
for domain, traits in domain_map.items():
    domain_proteins[domain] = set(prot[prot['trait'].isin(traits)]['feature'])

kidney = domain_proteins['Kidney']
bp = domain_proteins['Blood Pressure']
lipid = domain_proteins['Lipid']

# ── Plot ──
fig, ax = plt.subplots(figsize=(10, 9))

v = venn3(
    [kidney, bp, lipid],
    set_labels=('Kidney', 'Blood Pressure', 'Lipid'),
    ax=ax
)

# Colors: Kidney=green, BP=red, Lipid=blue
color_map = {
    '100': '#4CAF50',  # Kidney only - green
    '010': '#EF5350',  # BP only - red
    '001': '#42A5F5',  # Lipid only - blue
    '110': '#AB47BC',  # Kidney+BP - purple
    '101': '#26A69A',  # Kidney+Lipid - teal
    '011': '#FFA726',  # BP+Lipid - orange
    '111': '#78909C',  # All three - grey
}

for pid in ['100', '010', '001', '110', '101', '011', '111']:
    patch = v.get_patch_by_id(pid)
    if patch:
        patch.set_alpha(0.50)
        patch.set_color(color_map.get(pid, '#888'))
        patch.set_edgecolor('white')
        patch.set_linewidth(2.5)

# Set labels - large and bold
for text in v.set_labels:
    if text:
        text.set_fontsize(18)
        text.set_fontweight('bold')

# Annotate each region
regions = {
    '100': kidney - bp - lipid,
    '010': bp - kidney - lipid,
    '001': lipid - kidney - bp,
    '110': (kidney & bp) - lipid,
    '101': (kidney & lipid) - bp,
    '011': (bp & lipid) - kidney,
    '111': kidney & bp & lipid,
}

for region_id, proteins in regions.items():
    label = v.get_label_by_id(region_id)
    if label and proteins:
        count = len(proteins)
        names = '\n'.join(sorted(proteins))
        if count <= 15:
            label.set_text(f"{count}\n{names}")
            label.set_fontsize(12)
            label.set_fontweight('normal')
        else:
            label.set_text(str(count))
            label.set_fontsize(18)
            label.set_fontweight('bold')
    elif label:
        label.set_fontsize(18)
        label.set_fontweight('bold')

ax.set_title(
    'Tier 1 Proteins by Trait Domain',
    fontsize=20, fontweight='bold', pad=20
)

plt.tight_layout()
out = '/path/to/data/ukb_analysis/venn_tier1_proteins_3domain.png'
plt.savefig(out, dpi=300, bbox_inches='tight', facecolor='white')
print(f"Saved: {out}")
plt.close()
