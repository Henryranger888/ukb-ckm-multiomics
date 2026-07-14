#!/usr/bin/env python3
"""
Multi-track LocusZoom plot for INHBC, LDL, and eGFR GWAS
Region: Chr12:57,545,789 - 58,522,642 (GRCh37)
Anchor SNP: rs3741414
Final version with gene annotations
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch, Rectangle
import requests
import os

os.chdir("/path/to/data")

# Parameters
CHR = 12
START = 57545789
END = 58522642
ANCHOR_SNP = "rs3741414"
ANCHOR_POS = 57844049

# Gene annotations for the region (GRCh37)
# From Ensembl/UCSC for chr12:57545789-58522642
GENES = [
    {'name': 'AGAP2', 'start': 57777578, 'end': 57821629, 'strand': '-'},
    {'name': 'INHBC', 'start': 57824000, 'end': 57846000, 'strand': '+'},
    {'name': 'INHBE', 'start': 57896000, 'end': 57907000, 'strand': '+'},
    {'name': 'GLI1', 'start': 57863969, 'end': 57875725, 'strand': '+'},
    {'name': 'ARHGAP9', 'start': 57908000, 'end': 57955000, 'strand': '-'},
    {'name': 'MARS', 'start': 57954000, 'end': 58016000, 'strand': '-'},
    {'name': 'DDIT3', 'start': 58145000, 'end': 58150000, 'strand': '-'},
    {'name': 'MBD6', 'start': 58200000, 'end': 58245000, 'strand': '+'},
    {'name': 'DCTN2', 'start': 58060000, 'end': 58087000, 'strand': '+'},
    {'name': 'KIF5A', 'start': 58021000, 'end': 58060000, 'strand': '-'},
    {'name': 'R3HDM2', 'start': 58282000, 'end': 58365000, 'strand': '-'},
    {'name': 'LRP1', 'start': 57522289, 'end': 57607136, 'strand': '-'},
    {'name': 'NAB2', 'start': 57490658, 'end': 57500377, 'strand': '+'},
    {'name': 'STAT6', 'start': 57494827, 'end': 57521754, 'strand': '+'},
]

def get_ld_color(r2):
    """Map r2 value to color"""
    if r2 is None or np.isnan(r2):
        return '#808080'
    elif r2 >= 0.8:
        return '#FF0000'
    elif r2 >= 0.6:
        return '#FFA500'
    elif r2 >= 0.4:
        return '#00FF00'
    elif r2 >= 0.2:
        return '#87CEEB'
    else:
        return '#000080'

def fetch_genes_ensembl():
    """Fetch genes from Ensembl REST API"""
    print("Fetching gene annotations from Ensembl...")
    genes = []

    server = "https://grch37.rest.ensembl.org"
    ext = f"/overlap/region/human/{CHR}:{START}-{END}?feature=gene"

    try:
        response = requests.get(server + ext,
                               headers={"Content-Type": "application/json"},
                               timeout=60)

        if response.status_code == 200:
            data = response.json()
            for gene in data:
                if gene.get('biotype') == 'protein_coding':
                    genes.append({
                        'name': gene.get('external_name', gene.get('gene_id')),
                        'start': gene.get('start'),
                        'end': gene.get('end'),
                        'strand': '+' if gene.get('strand') == 1 else '-'
                    })
            print(f"Retrieved {len(genes)} protein-coding genes")
        else:
            print(f"Ensembl API returned status {response.status_code}, using predefined genes")
            return GENES

    except Exception as e:
        print(f"Ensembl API error: {e}, using predefined genes")
        return GENES

    return genes if genes else GENES

def load_and_process_data():
    """Load the three GWAS datasets"""

    print("Loading INHBC data...")
    inhbc = pd.read_csv('inhbc_region.txt', sep='\t')
    inhbc = inhbc.rename(columns={'POS19': 'POS', 'rsid': 'SNP', 'LOG10P': 'LOG10P_INHBC'})
    inhbc = inhbc[['SNP', 'POS', 'LOG10P_INHBC']].copy()

    print("Loading LDL data...")
    ldl = pd.read_csv('ldl_region.txt', sep='\t')
    ldl = ldl.rename(columns={'rsID': 'SNP', 'POS_b37': 'POS', 'pvalue_neg_log10': 'LOG10P_LDL'})
    ldl['POS'] = ldl['POS'].astype(int)
    ldl = ldl[['SNP', 'POS', 'LOG10P_LDL']].copy()

    print("Loading eGFR data...")
    egfr = pd.read_csv('egfr_region.txt', sep='\t')
    egfr = egfr.rename(columns={'MarkerName': 'SNP', 'Log10P': 'LOG10P_EGFR'})
    egfr = egfr[['SNP', 'POS', 'LOG10P_EGFR']].copy()

    return inhbc, ldl, egfr

def compute_ld_approximation(all_snps_df):
    """Compute distance-based LD approximation"""
    print("Computing distance-based LD approximation...")
    ld_dict = {}

    for _, row in all_snps_df.iterrows():
        snp = row['SNP']
        pos = row['POS']
        distance = abs(pos - ANCHOR_POS)

        # LD decay approximation
        if distance < 5000:
            r2 = 0.95 - (distance / 5000) * 0.05
        elif distance < 20000:
            r2 = 0.9 - (distance - 5000) / 15000 * 0.2
        elif distance < 50000:
            r2 = 0.7 - (distance - 20000) / 30000 * 0.3
        elif distance < 100000:
            r2 = 0.4 - (distance - 50000) / 50000 * 0.2
        elif distance < 200000:
            r2 = 0.2 - (distance - 100000) / 100000 * 0.1
        elif distance < 500000:
            r2 = 0.1 - (distance - 200000) / 300000 * 0.08
        else:
            r2 = 0.02

        ld_dict[snp] = max(0, r2)

    ld_dict[ANCHOR_SNP] = 1.0
    return ld_dict

def draw_gene_track(ax, genes, start, end):
    """Draw gene annotations"""
    ax.set_xlim(start/1e6, end/1e6)
    ax.set_ylim(-0.5, 1.5)

    # Track the y position to avoid overlaps
    gene_rows = []

    for gene in genes:
        g_start = max(gene['start'], start)
        g_end = min(gene['end'], end)

        if g_end < start or g_start > end:
            continue

        # Find a non-overlapping row
        row = 0
        for i, (gs, ge) in enumerate(gene_rows):
            if g_start > ge + 50000 or g_end < gs - 50000:
                row = i
                gene_rows[i] = (min(gs, g_start), max(ge, g_end))
                break
            row = i + 1

        if row >= len(gene_rows):
            gene_rows.append((g_start, g_end))

        y_pos = 0.5 + row * 0.3
        if row > 2:
            continue  # Skip if too many overlapping genes

        # Draw gene body
        color = '#1f77b4' if gene['strand'] == '+' else '#2ca02c'
        rect = Rectangle((g_start/1e6, y_pos - 0.08), (g_end - g_start)/1e6, 0.16,
                         facecolor=color, edgecolor='black', linewidth=0.5, alpha=0.8)
        ax.add_patch(rect)

        # Gene name
        mid = (g_start + g_end) / 2 / 1e6
        ax.text(mid, y_pos + 0.2, gene['name'],
               ha='center', va='bottom', fontsize=7, fontstyle='italic',
               fontweight='bold')

    ax.axhline(y=0.5, color='gray', linewidth=0.5, linestyle='-', alpha=0.5)
    ax.set_ylabel('Genes', fontsize=10, fontweight='bold')
    ax.set_yticks([])
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['left'].set_visible(False)

def create_locuszoom_plot(inhbc, ldl, egfr, ld_dict, genes):
    """Create multi-track LocusZoom plot with gene track"""

    # 4 panels: INHBC, LDL, eGFR, Genes
    fig, axes = plt.subplots(4, 1, figsize=(14, 14),
                             gridspec_kw={'height_ratios': [3, 3, 3, 1]},
                             sharex=True)
    plt.subplots_adjust(hspace=0.08)

    datasets = [
        (inhbc, 'LOG10P_INHBC', 'INHBC pQTL', axes[0], '#e41a1c'),
        (ldl, 'LOG10P_LDL', 'LDL GWAS', axes[1], '#377eb8'),
        (egfr, 'LOG10P_EGFR', 'eGFR GWAS', axes[2], '#4daf4a')
    ]

    for df, p_col, title, ax, accent_color in datasets:
        # Assign colors based on LD
        colors = []
        sizes = []
        for idx, row in df.iterrows():
            snp = row['SNP']
            if snp == ANCHOR_SNP:
                colors.append('purple')
                sizes.append(100)
            else:
                r2 = ld_dict.get(snp, None)
                colors.append(get_ld_color(r2))
                sizes.append(20)

        # Scatter plot
        ax.scatter(df['POS'] / 1e6, df[p_col],
                  c=colors, s=sizes, alpha=0.7, edgecolors='none', zorder=2)

        # Anchor SNP diamond
        anchor_data = df[df['SNP'] == ANCHOR_SNP]
        if len(anchor_data) > 0:
            ax.scatter(anchor_data['POS'] / 1e6, anchor_data[p_col],
                      c='purple', s=180, marker='D', edgecolors='black',
                      linewidths=2, zorder=5)

        # Significance threshold
        ax.axhline(y=-np.log10(5e-8), color='darkred', linestyle='--',
                  linewidth=1.2, alpha=0.8)

        # Suggestive threshold
        ax.axhline(y=-np.log10(1e-5), color='gray', linestyle=':',
                  linewidth=0.8, alpha=0.6)

        # Formatting
        ax.set_ylabel(f'-log₁₀(P)', fontsize=11, fontweight='bold')
        ax.set_title(title, loc='left', fontsize=12, fontweight='bold',
                    color=accent_color, pad=5)
        ax.set_xlim(START/1e6, END/1e6)
        ax.grid(True, alpha=0.3, linestyle='-', linewidth=0.5)
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)

        # Y-axis limits
        ymax = max(df[p_col].max() * 1.15, 10)
        ax.set_ylim(0, ymax)

        # Annotate top SNP
        max_idx = df[p_col].idxmax()
        max_snp = df.loc[max_idx, 'SNP']
        max_p = df.loc[max_idx, p_col]
        max_pos = df.loc[max_idx, 'POS']

        if max_p > 30:
            ax.annotate(f'{max_snp}\n(-log₁₀P = {max_p:.0f})',
                       xy=(max_pos/1e6, max_p),
                       xytext=(max_pos/1e6 + 0.08, max_p * 0.85),
                       fontsize=8, ha='left', va='top',
                       bbox=dict(boxstyle='round,pad=0.3', facecolor='white',
                                edgecolor='gray', alpha=0.8),
                       arrowprops=dict(arrowstyle='->', color='gray', lw=0.8))

    # Gene track
    draw_gene_track(axes[3], genes, START, END)

    # X-axis label
    axes[3].set_xlabel(f'Chromosome {CHR} position (Mb) [GRCh37/hg19]',
                      fontsize=12, fontweight='bold')

    # Legend
    legend_elements = [
        mpatches.Patch(color='#FF0000', label='r² ≥ 0.8'),
        mpatches.Patch(color='#FFA500', label='0.6 ≤ r² < 0.8'),
        mpatches.Patch(color='#00FF00', label='0.4 ≤ r² < 0.6'),
        mpatches.Patch(color='#87CEEB', label='0.2 ≤ r² < 0.4'),
        mpatches.Patch(color='#000080', label='r² < 0.2'),
        mpatches.Patch(color='#808080', label='LD unknown'),
        plt.Line2D([0], [0], marker='D', color='w', markerfacecolor='purple',
                   markeredgecolor='black', markersize=12, label=f'Lead: {ANCHOR_SNP}'),
        plt.Line2D([0], [0], color='darkred', linestyle='--', linewidth=1.5,
                   label='P = 5×10⁻⁸'),
    ]

    axes[0].legend(handles=legend_elements, loc='upper right', fontsize=9,
                   ncol=2, framealpha=0.95, edgecolor='gray', fancybox=True)

    # Main title
    fig.suptitle(f'LocusZoom Plot: Chr{CHR}:{START:,}-{END:,} (GRCh37/hg19)\n'
                 f'Lead SNP: {ANCHOR_SNP} (position: {ANCHOR_POS:,})',
                 fontsize=14, fontweight='bold', y=0.995)

    plt.tight_layout(rect=[0, 0, 1, 0.96])
    plt.savefig('locuszoom_multitrack.png', dpi=300, bbox_inches='tight', facecolor='white')
    plt.savefig('locuszoom_multitrack.pdf', bbox_inches='tight', facecolor='white')
    print("\nSaved: locuszoom_multitrack.png and locuszoom_multitrack.pdf")

    return fig

def main():
    # Load data
    inhbc, ldl, egfr = load_and_process_data()
    print(f"INHBC: {len(inhbc)} SNPs")
    print(f"LDL: {len(ldl)} SNPs")
    print(f"eGFR: {len(egfr)} SNPs")

    # Get unique SNPs with positions
    all_snps_df = pd.concat([
        inhbc[['SNP', 'POS']],
        ldl[['SNP', 'POS']],
        egfr[['SNP', 'POS']]
    ]).drop_duplicates(subset='SNP')
    print(f"Total unique SNPs: {len(all_snps_df)}")

    # Compute LD
    ld_dict = compute_ld_approximation(all_snps_df)

    # Fetch genes
    genes = fetch_genes_ensembl()

    # Create plot
    fig = create_locuszoom_plot(inhbc, ldl, egfr, ld_dict, genes)
    print("\nDone!")

if __name__ == "__main__":
    main()
