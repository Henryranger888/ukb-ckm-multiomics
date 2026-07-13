#!/usr/bin/env python3
"""
UpSet plots for trait overlap of significant features (FDR < 0.05).
Generates two plots:
  1. Metabolomics: overlap of significant metabolites across 12 traits
  2. Proteomics:   overlap of significant proteins across 12 traits
"""

import pandas as pd
import numpy as np
from upsetplot import UpSet, from_memberships
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

# ── Paths ───────────────────────────────────────────────────────────────────────
BASE = Path("/path/to/data/ukb_analysis")
V0129 = BASE / "association_study_v0129"
KIDNEY = BASE / "kidney_regression_results"

FDR_THRESHOLD = 0.05

# ── Define all trait → file mappings ────────────────────────────────────────────
METABOLOMICS_FILES = [
    # ── Kidney ──
    ("Baseline eGFR",  KIDNEY / "egfr_metabolomics_results.csv"),
    ("eGFR Slope",     V0129 / "egfr_slope_lm_metabolomics_results.csv"),
    ("UACR",           KIDNEY / "uacr_metabolomics_results.csv"),
    ("Kidney Event",   V0129 / "kidney_cox_metabolomics_results.csv"),
    # ── Cardiovascular ──
    ("SBP",            V0129 / "sbp_adjusted_lm_metabolomics_results.csv"),
    ("DBP",            V0129 / "dbp_adjusted_lm_metabolomics_results.csv"),
    ("CAD",            V0129 / "cad_cox_metabolomics_results.csv"),
    # ── Metabolic ──
    ("BMI",            V0129 / "bmi_lm_metabolomics_results.csv"),
    ("LDL",            V0129 / "ldl_adjusted_lm_metabolomics_results.csv"),
    ("HDL",            V0129 / "hdl_lm_metabolomics_results.csv"),
    ("TG",             V0129 / "tg_lm_metabolomics_results.csv"),
    ("T2DM",           V0129 / "t2dm_cox_metabolomics_results.csv"),
]

PROTEOMICS_FILES = [
    # ── Kidney ──
    ("Baseline eGFR",  KIDNEY / "egfr_proteomics_results.csv"),
    ("eGFR Slope",     V0129 / "egfr_slope_lm_proteomics_results.csv"),
    ("UACR",           KIDNEY / "uacr_proteomics_results.csv"),
    ("Kidney Event",   V0129 / "kidney_cox_proteomics_results.csv"),
    # ── Cardiovascular ──
    ("SBP",            V0129 / "sbp_adjusted_lm_proteomics_results.csv"),
    ("DBP",            V0129 / "dbp_adjusted_lm_proteomics_results.csv"),
    ("CAD",            V0129 / "cad_cox_proteomics_results.csv"),
    # ── Metabolic ──
    ("BMI",            V0129 / "bmi_lm_proteomics_results.csv"),
    ("LDL",            V0129 / "ldl_adjusted_lm_proteomics_results.csv"),
    ("HDL",            V0129 / "hdl_lm_proteomics_results.csv"),
    ("TG",             V0129 / "tg_lm_proteomics_results.csv"),
    ("T2DM",           V0129 / "t2dm_cox_proteomics_results.csv"),
]


def load_significant_features(file_list):
    """Load significant features per trait. Returns {trait: set(features)}."""
    trait_sets = {}
    for trait, fpath in file_list:
        df = pd.read_csv(fpath)
        sig = df.loc[df["fdr_q"] < FDR_THRESHOLD, "feature"].str.strip().str.lower()
        trait_sets[trait] = set(sig)
        print(f"  {trait:20s}: {len(trait_sets[trait]):>5d} significant features  ({fpath.name})")
    return trait_sets


def build_boolean_df(trait_sets):
    """Build a boolean DataFrame: rows=features, columns=traits."""
    all_features = sorted(set().union(*trait_sets.values()))
    trait_names = list(trait_sets.keys())
    
    data = {}
    for trait in trait_names:
        data[trait] = [feat in trait_sets[trait] for feat in all_features]
    
    df = pd.DataFrame(data, index=all_features)
    return df


def make_upset_plot(trait_sets, title, out_path, min_subset=2, max_subsets=None,
                    figsize=(20, 10), count_fontsize=7):
    """Create and save an UpSet plot using boolean DataFrame approach."""
    df = build_boolean_df(trait_sets)
    
    # Convert to MultiIndex for UpSet
    trait_names = list(trait_sets.keys())
    mi = pd.MultiIndex.from_frame(df[trait_names])
    data = pd.Series(np.ones(len(df)), index=mi)
    data = data.groupby(level=list(range(len(trait_names)))).sum().astype(int)
    
    # Filter to top N subsets if requested
    if max_subsets is not None:
        # Get subset sizes, sort, and filter
        filtered = data[data >= min_subset].sort_values(ascending=False)
        if len(filtered) > max_subsets:
            cutoff = int(filtered.iloc[max_subsets - 1])
            min_subset = max(min_subset, cutoff)
            print(f"  Showing top {max_subsets} intersections (min_subset raised to {min_subset})")
    
    upset = UpSet(
        data,
        subset_size="sum",
        show_counts=False,       # disable to avoid matplotlib text bug
        sort_by="cardinality",
        min_subset_size=min_subset,
        facecolor="#2166ac",
        element_size=36,
    )
    axes_dict = upset.plot()
    fig = plt.gcf()
    
    # Manually add count labels on the bars
    intersections_ax = axes_dict.get("intersections", None)
    if intersections_ax is not None:
        for bar in intersections_ax.patches:
            h = bar.get_height()
            if h > 0:
                intersections_ax.text(
                    bar.get_x() + bar.get_width() / 2.0, 
                    h + 0.5,
                    f"{int(h)}", 
                    ha="center", va="bottom", fontsize=count_fontsize,
                    fontweight="bold"
                )
    
    fig.suptitle(title, fontsize=15, fontweight="bold", y=1.02)
    fig.set_size_inches(figsize)
    fig.savefig(out_path, dpi=200, bbox_inches="tight", facecolor="white")
    print(f"\n✅ Saved: {out_path}")
    plt.close()


# ── Main ────────────────────────────────────────────────────────────────────────
if __name__ == "__main__":
    print("=" * 70)
    print("METABOLOMICS — Loading significant features (FDR < 0.05)")
    print("=" * 70)
    met_sets = load_significant_features(METABOLOMICS_FILES)
    all_met = set().union(*met_sets.values())
    print(f"\n  Total unique metabolites: {len(all_met)}")

    make_upset_plot(
        met_sets,
        "Metabolomics — Significant Feature Overlap Across 12 Traits (FDR < 0.05)",
        BASE / "upset_metabolomics.png",
        min_subset=2,
    )

    print("\n" + "=" * 70)
    print("PROTEOMICS — Loading significant features (FDR < 0.05)")
    print("=" * 70)
    prot_sets = load_significant_features(PROTEOMICS_FILES)
    all_prot = set().union(*prot_sets.values())
    print(f"\n  Total unique proteins: {len(all_prot)}")

    make_upset_plot(
        prot_sets,
        "Proteomics — Significant Feature Overlap Across 12 Traits (FDR < 0.05)",
        BASE / "upset_proteomics.png",
        min_subset=5,
        max_subsets=40,
        figsize=(22, 10),
        count_fontsize=8,
    )

    # ── Summary table ——
    print("\n" + "=" * 70)
    print("SUMMARY")
    print("=" * 70)
    print(f"\n{'Platform':<15} {'Total Features':<18} {'Traits':<8}")
    print(f"{'Metabolomics':<15} {len(all_met):<18} {len(met_sets):<8}")
    print(f"{'Proteomics':<15} {len(all_prot):<18} {len(prot_sets):<8}")

    print(f"\n{'Trait':<20} {'Metabolomics':<15} {'Proteomics':<15}")
    print("-" * 50)
    for trait in [t for t, _ in METABOLOMICS_FILES]:
        m = len(met_sets.get(trait, set()))
        p = len(prot_sets.get(trait, set()))
        print(f"{trait:<20} {m:<15} {p:<15}")
