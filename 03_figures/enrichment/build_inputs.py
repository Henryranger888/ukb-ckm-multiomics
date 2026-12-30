"""Prepare protein sets for Figures S1, S5, 6A and the corresponding 6B matrix."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd

GROUPS = {
    "baseline_kidney": ["Baseline_eGFR", "UACR"],
    "longitudinal_kidney": ["eGFR_Slope", "Kidney"],
    "lipids": ["HDL", "LDL", "TG"],
    "blood_pressure": ["SBP", "DBP"],
}
DOMAINS = {
    "eGFR": "Kidney", "CAD": "Cardiovascular", "SBP": "Cardiovascular",
    "DBP": "Cardiovascular", "BMI": "Metabolism", "T2DM": "Metabolism",
    "LDL": "Metabolism", "HDL": "Metabolism", "TG": "Metabolism",
}
CLINICAL = {x for g in GROUPS.values() for x in g} | {"BMI", "CAD", "T2DM"}


def get_proteins(path):
    x = pd.read_csv(path, float_precision="round_trip")
    if "omic_type" in x:
        x = x.loc[x.omic_type == "proteomics"].copy()
    if "q" not in x and "fdr" in x:
        x = x.rename(columns={"fdr": "q"})
    x["feature"] = x.feature.str.strip().str.upper()
    if x.feature.isna().any() or x.empty:
        raise ValueError("Check protein identifiers and omic_type")
    return x


def screen_tables(tables, args):
    if args.screen:
        parts = []
        for pair in args.screen:
            name, path = pair.split("=", 1)
            parts.append(get_proteins(path).assign(trait=name))
        x = pd.concat(parts, ignore_index=True)
    else:
        x = get_proteins(args.clinical)
    if set(x.trait) != CLINICAL:
        raise ValueError(f"Expected these clinical traits: {sorted(CLINICAL)}")
    x["q"] = pd.to_numeric(x.q.replace("<1E-300", "1e-300"))
    if not x.q.between(0, 1).all() or x.duplicated(["trait", "feature"]).any():
        raise ValueError("Supply one nonmissing q in [0, 1] per trait and protein")
    q = x.pivot(index="feature", columns="trait", values="q")
    if q.isna().any().any():
        raise ValueError("Protein panels differ between traits")
    event = x.loc[x.trait == "Kidney"].set_index("feature").reindex(q.index)
    b = pd.to_numeric(event["beta"]) if "beta" in event and event.beta.notna().all() else np.log(event["hr"])
    if not np.isfinite(b).all():
        raise ValueError("Kidney needs a finite log HR (beta) or positive HR (hr)")
    q.assign(Kidney_logHR=b).to_csv(tables / "clinical_q_and_kidney_logHR.csv")
    return q, b


def make_s1(q, tables):
    membership = pd.DataFrame({k: q[v].lt(.05).all(axis=1) for k, v in GROUPS.items()})
    membership["n_groups"] = membership.sum(axis=1)
    m = membership.astype(int)
    m.to_csv(tables / "S1_membership.csv")
    # Include the outside region as a check on the full panel denominator.
    regions = m.groupby(list(m.columns)).size().rename("n_proteins").reset_index()
    regions.to_csv(tables / "S1_regions.csv", index=False)
    by_n = m.n_groups.value_counts().sort_index().reindex(range(5), fill_value=0)
    print("S1 group totals", m[list(GROUPS)].sum().to_dict())
    print("S1 exact memberships", by_n.to_dict(), "at least three", by_n.loc[3:].sum())


def make_6(q, path, tables):
    # Apply the same protein rules as build_tier_list.py. Baseline kidney
    # phenotypes are used in S1 only. A single lead must meet both genetic tests.
    x = get_proteins(path)
    cols = ["feature", "trait", "chrom", "pos", "pp_h4", "smr_p", "heidi_p"]
    x = x[cols].copy()
    for c in cols[2:]:
        x[c] = pd.to_numeric(x[c])
    for c in ["pp_h4", "smr_p", "heidi_p"]:
        if not x[c].dropna().between(0, 1).all():
            raise ValueError(f"Invalid {c}")
    if x[cols[:4]].isna().any().any() or not set(x.trait) <= DOMAINS.keys():
        raise ValueError("Check lead positions and genetic trait names")
    x = x.loc[x.pp_h4.gt(.8) & ~(x.chrom.eq(6) & x.pos.between(25500000, 34000000))].drop_duplicates()
    if x.duplicated(cols[:4]).any() or not x.feature.isin(q.index).all():
        raise ValueError("Inconsistent leads or protein identifiers")
    passed = q.lt(.05)
    passed["eGFR"] = passed.eGFR_Slope | passed.Kidney
    x = x.loc[[passed.at[gene, trait] for gene, trait in zip(x.feature, x.trait)]]
    x = x.loc[x.smr_p.lt(.05) & x.heidi_p.notna()].copy()
    x["pass_heidi"] = x.heidi_p.gt(.01)
    x = x.sort_values(["pass_heidi", "smr_p", "pp_h4", "chrom", "pos"],
                      ascending=[False, True, False, True, True]).drop_duplicates(["feature", "trait"])
    x["domain"] = x.trait.map(DOMAINS)
    tier = x[x.pass_heidi]
    proteins = tier.groupby("feature").agg(n_traits=("trait", "size"),
                                          best_p=("smr_p", "min"),
                                          n_domains=("domain", "nunique"),
                                          domain=("domain", "first"))
    proteins["order_group"] = proteins.domain.map({"Kidney": 1, "Cardiovascular": 2, "Metabolism": 3})
    multiple = proteins.n_domains.gt(1)
    proteins.loc[multiple, "order_group"] = proteins.loc[multiple, "n_domains"] + 2
    proteins = proteins.sort_values(["order_group", "n_traits", "best_p", "feature"])
    proteins.loc[proteins.n_traits.gt(1), "domain"] = "Cross_trait"
    proteins.to_csv(tables / "6B_proteins.csv")
    cells = x.loc[x.feature.isin(proteins.index)]
    cells.to_csv(tables / "6B_cells.csv", index=False)
    print(f"6B {len(proteins)} proteins, {len(tier)} pass, {len(cells)-len(tier)} fail")
    return {g: sorted(sub.index) for g, sub in proteins.groupby("domain")}


def main():
    ap = ArgumentParser(description=__doc__)
    input_type = ap.add_mutually_exclusive_group(required=True)
    input_type.add_argument("--clinical", type=Path, help="Long-format aggregate association CSV")
    input_type.add_argument("--screen", nargs="+", help="One trait=aggregate.csv entry per screen")
    ap.add_argument("--loci", type=Path, required=True, help="Lead-level coloc and SMR CSV")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    tables = args.out / "tables"
    tables.mkdir(parents=True, exist_ok=True)
    q, beta = screen_tables(tables, args)
    make_s1(q, tables)
    sig = q.Kidney.lt(.05)
    if (beta[sig] == 0).any():
        raise ValueError("A significant event association has undefined direction")
    events = {"All": list(q.index[sig]), "Higher": list(q.index[sig & (beta > 0)]),
              "Lower": list(q.index[sig & (beta < 0)])}
    print("S5", {g: len(v) for g, v in events.items()})
    print("Kidney event and slope overlap", (sig & q.eGFR_Slope.lt(.05)).sum(),
          "event only", (sig & q.eGFR_Slope.ge(.05)).sum(),
          "slope only", (~sig & q.eGFR_Slope.lt(.05)).sum())
    domains = make_6(q, args.loci, tables)
    print("6A", {g: len(v) for g, v in domains.items()})
    records = [(fig, key, p) for fig, data in [("S5", events), ("6A", domains)]
               for key, values in data.items() for p in values]
    pd.DataFrame(records, columns=["Analysis", "Group", "protein"]).to_csv(tables / "input_groups.csv", index=False)
    inputs = {"protein_loci": args.loci}
    if args.screen:
        inputs.update(dict(s.split("=", 1) for s in args.screen))
    else:
        inputs["clinical"] = args.clinical
    pd.DataFrame([(k, sha256(Path(path).read_bytes()).hexdigest()) for k, path in inputs.items()],
                 columns=["input", "sha256"]).to_csv(tables / "source_hashes.csv", index=False)


if __name__ == "__main__":
    main()
