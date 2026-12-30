"""Assign the three manuscript evidence tiers to biomarker–trait pairs."""

import argparse
from pathlib import Path

import pandas as pd
from statsmodels.stats.multitest import multipletests


PAIR = ["omic_type", "trait", "feature"]
LOCUS = PAIR + ["chrom", "pos"]
TRAITS = {"BMI", "CAD", "DBP", "HDL", "LDL", "SBP", "T2DM", "TG", "eGFR"}
LAYERS = {"proteomics", "metabolomics"}


def read_leads(path, omic):
    """Read a complete lead table or the per-exposure files from the SMR run."""
    if path.is_dir():
        files = sorted(path.glob("smr_*.txt"))
        if not files:
            raise ValueError(f"No SMR files in {path}")
        fields = {"Exposure": "feature", "Trait": "trait", "Chr": "chrom",
                  "Pos": "pos", "Coloc_Lead_SNP": "lead_snp", "PP.H4": "pp_h4",
                  "p_SMR": "smr_p", "p_HEIDI": "heidi_p"}
        frames = (pd.read_csv(f, sep="\t", usecols=list(fields), na_values=["-"])
                  for f in files)
        df = pd.concat(frames, ignore_index=True).rename(columns=fields)
    else:
        df = pd.read_csv(path)
    df["omic_type"] = omic
    return df[LOCUS + ["lead_snp", "pp_h4", "smr_p", "heidi_p"]]


def validate(df, columns):
    if df[PAIR].isna().any().any() or not set(df.omic_type) <= LAYERS:
        raise ValueError("Check biomarker, trait and omic_type fields")
    prot = df.omic_type.eq("proteomics")
    df.loc[prot, "feature"] = df.loc[prot, "feature"].str.upper()
    for col in columns:
        df[col] = pd.to_numeric(df[col])
        if not df[col].dropna().between(0, 1).all():
            raise ValueError(f"Expected {col} in [0, 1]")


def clinical_support(associations):
    """Either longitudinal kidney outcome can support the eGFR genetic link."""
    a = associations.copy()
    if "q" not in a and "fdr" in a:
        a = a.rename(columns={"fdr": "q"})
    # Some clinical tables report very small q-values as an upper bound.
    a["q"] = a["q"].replace("<1E-300", 1e-300)
    validate(a, ["q"])
    renal = {"eGFR_Slope": "eGFR", "Kidney": "eGFR"}
    allowed = (TRAITS - {"eGFR"}) | set(renal) | {"Baseline_eGFR", "UACR"}
    if not set(a.trait) <= allowed or a.duplicated(PAIR).any():
        raise ValueError("Supply one row per feature and clinical endpoint. Check trait names.")
    a = a[~a.trait.isin(["Baseline_eGFR", "UACR"])].copy()
    a["trait"] = a.trait.replace(renal)
    if a.q.isna().any():
        raise ValueError("Missing clinical q values")
    a["phenotype_pass"] = a.q.lt(0.05)
    return a.groupby(PAIR, as_index=False).phenotype_pass.any()


def assign_tiers(leads, associations, protein_heidi=0.01):
    d = leads.copy()
    validate(d, ["pp_h4", "smr_p", "heidi_p"])
    if not set(d.trait) <= TRAITS or d[LOCUS].isna().any().any():
        raise ValueError("Check trait names and GRCh37 lead coordinates")
    for col in ["chrom", "pos"]:
        d[col] = pd.to_numeric(d[col])
    mhc = d.chrom.eq(6) & d.pos.between(25_500_000, 34_000_000)
    d = d[d.pp_h4.gt(0.8) & ~mhc].copy()

    # Collapse duplicate lead positions before correcting for multiple testing.
    if d.duplicated(LOCUS).any():
        conflict = d.groupby(LOCUS)[["pp_h4", "smr_p", "heidi_p"]].nunique()
        if conflict.gt(1).any().any():
            raise ValueError("Conflicting results at a repeated lead position")
        d = d.sort_values(["smr_p", "heidi_p"], na_position="last").drop_duplicates(LOCUS)

    d = d.merge(clinical_support(associations), how="left", on=PAIR, validate="m:1")
    if d.phenotype_pass.isna().any():
        raise ValueError("Missing clinical results for one or more genetic pairs. "
                         "Exclude unassessed traits from both inputs and check biomarker names.")
    d["phenotype_pass"] = d.phenotype_pass.eq(True)
    nmr = d.omic_type.eq("metabolomics")
    tested = nmr & d.smr_p.notna()
    d["smr_q"] = float("nan")
    d.loc[tested, "smr_q"] = d[tested].groupby("trait").smr_p.transform(
        lambda p: multipletests(p, method="fdr_bh")[1]
    )
    # Use unrounded SMR input for BH. The tables show values below 1E-300
    # as a bound. Apply this convention only after adjustment, before log plots.
    for col in ("smr_p", "smr_q", "heidi_p"):
        d[col] = d[col].clip(lower=1e-300)
    # SMR and HEIDI must pass at the same lead.
    d["smr_pass"] = d.smr_p.where(~nmr, d.smr_q).lt(0.05)
    d["heidi_pass"] = d.heidi_p.gt(nmr.map({True: 0.05, False: protein_heidi}))
    d["tier"] = 3
    d.loc[d.phenotype_pass, "tier"] = 2
    d.loc[d.phenotype_pass & d.smr_pass & d.heidi_pass, "tier"] = 1

    # Use the lowest SMR P among leads in the best tier, breaking ties by PP.H4.
    pairs = d.sort_values(["tier", "smr_p", "pp_h4", "chrom", "pos"],
                          ascending=[True, True, False, True, True]).drop_duplicates(PAIR)
    return d.sort_values(LOCUS), pairs.sort_values(PAIR)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--proteins", type=Path, help="Cis-pQTL leads or SMR results directory")
    parser.add_argument("--metabolites", type=Path, help="mQTL leads or SMR results directory")
    parser.add_argument("--associations", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--protein-heidi", type=float, choices=(0.01, 0.05), default=0.01)
    args = parser.parse_args()
    inputs = [(args.proteins, "proteomics"), (args.metabolites, "metabolomics")]
    tables = [read_leads(path, omic) for path, omic in inputs if path]
    if not tables:
        parser.error("Supply --proteins or --metabolites or both")
    leads, pairs = assign_tiers(pd.concat(tables, ignore_index=True),
                                pd.read_csv(args.associations), args.protein_heidi)
    args.out.mkdir(parents=True, exist_ok=True)
    leads.to_csv(args.out / "lead_evidence.csv", index=False)
    pairs.to_csv(args.out / "evidence_tiers.csv", index=False)

    # The figure scripts use the legacy tier3 name for manuscript Tier 1.
    top = pairs[pairs.tier.eq(1)].copy()
    top["tier3"] = True
    top["pass_both_smr_p"] = top.smr_p
    top["pass_both_heidi_p"] = top.heidi_p
    top.to_csv(args.out / "tier3_heidi_pass.csv", index=False)
    print(pairs.groupby(["omic_type", "tier"]).size().to_string())


if __name__ == "__main__":
    main()
