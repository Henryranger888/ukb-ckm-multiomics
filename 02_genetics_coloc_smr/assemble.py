"""Combine panel screens with colocalization leads and external estimates."""
from pathlib import Path
import argparse
import subprocess
import sys

import numpy as np
import pandas as pd

from build_tier_list import assign_tiers, PAIR

TRAITS = "BMI HDL LDL TG SBP DBP eGFR_Slope CAD T2DM Kidney".split()
LABEL = dict(HDL="HDL Cholesterol", LDL="LDL Cholesterol", TG="Triglycerides",
             DBP="Diastolic BP", SBP="Systolic BP", CAD="CAD", BMI="BMI",
             eGFR_Slope="eGFR Slope", Kidney="Kidney Event", T2DM="Type 2 Diabetes")
CATEGORY = dict(HDL="Lipid", LDL="Lipid", TG="Lipid", SBP="BP", DBP="BP", CAD="BP",
                eGFR="Kidney", T2DM="Glycemic", BMI="Glycemic")
DOMAIN = dict(Lipid="Metabolic", Glycemic="Metabolic", BP="Cardiovascular", Kidney="Kidney")


def read(path):
    return pd.read_csv(path, float_precision="round_trip")


def clinical(src, withhold=False):
    frames = []
    for j in range(1, 21):
        if withhold and j in (17, 18):
            continue
        a = read(src / f"S{j}.csv")
        if j % 2:
            a["feature"] = a.feature.str.upper()
        a["table"] = f"S{j}"
        a["trait"] = TRAITS[(j-1)//2]
        a["omic_type"] = "proteomics" if j % 2 else "metabolomics"
        if a.feature.duplicated().any() or a[["p", "q", "beta"]].isna().any().any():
            raise ValueError(f"Duplicate or incomplete results in S{j}")
        frames.append(a)
    return pd.concat(frames, ignore_index=True)


def hub_scores(top):
    proteins = top[top.omic_type == "proteomics"].copy()
    proteins["category"] = proteins.trait.map(CATEGORY)
    proteins["domain"] = proteins.category.map(DOMAIN)
    proteins["score"] = -np.log10(proteins.smr_p)
    scores = []
    for gene, group in proteins.groupby("feature"):
        if len(group) < 2:
            continue
        ss = group.groupby("category").score.sum().to_dict()
        edges = group.groupby("domain").size().to_dict()
        ee = sum(min(2 if k == "Metabolic" else 1, n) for k, n in edges.items())
        strengths = {c: np.log1p(v) * (.25 if c == "Lipid" else 1) for c, v in ss.items()}
        total = 2*len(edges) + 2*len(ss) + .2*ee + sum(strengths.values())
        bars = {}
        for domain, count in edges.items():
            bars[domain] = (2 + .2*min(count, 2 if domain == "Metabolic" else 1)
                            + sum(2+v for c, v in strengths.items() if DOMAIN[c] == domain))
        if not np.isclose(total, sum(bars.values())):
            raise ValueError("Domain components must sum to the score")
        scores.append(dict(protein=gene, DD=len(edges), TD=len(ss), EE=ee,
                           **{"S_"+c: ss.get(c, 0.) for c in DOMAIN}, SS=sum(strengths.values()),
                           Hub=total, lipid_033=total+.08*np.log1p(ss.get("Lipid", 0.)),
                           traits=" ".join(sorted(group.trait)), **bars))
    hubs = pd.DataFrame(scores).fillna(0).sort_values(["Hub", "protein"], ascending=[False, True])
    return hubs


def aric_table(a, hubs, external, top):
    # Evaluate each eligible clinical kidney endpoint separately in mapped hubs.
    rules = top[top.omic_type.eq("proteomics") & top.trait.ne("eGFR")]
    nonrenal = set(zip(rules.feature, rules.trait))
    x = a[(a.omic_type == "proteomics") & a.feature.isin(hubs.protein) &
          a.feature.isin(external.gene) & a.q.lt(.05)].copy()
    x = x.loc[[t in ("Kidney", "eGFR_Slope") or (g, t) in nonrenal
               for g, t in zip(x.feature, x.trait)]].copy()
    x["gene"] = x.feature
    x["trait"] = x.trait.map(LABEL)
    e = external["gene trait SeqId aric aric_lo aric_hi aric_p aric_n ukb_sd aric_sd".split()]
    for ci in ("ci_lo", "ci_hi"):
        idx = x.hr.notna()
        x.loc[idx, ci] = np.log(x.loc[idx, ci])
    x = x.merge(e, how="left", on=["gene", "trait"], validate="1:1")
    if x.aric_p.isna().any():
        raise ValueError("An eligible association needs external estimation")
    x["same"] = (x.beta * x.aric) > 0
    x["replicates"] = x.same & x.aric_p.lt(.05)
    x["ukb_scaled"] = x.beta / x.ukb_sd
    x["aric_scaled"] = x.aric / x.aric_sd
    x["ukb_rank"] = x.ukb_scaled.rank()
    x["aric_rank"] = x.aric_scaled.rank()
    return x.drop(columns=["hr", "omic_type", "feature"]).sort_values(["gene", "trait"])


def direction_table(a, top, effects):
    r = top[top.omic_type == "proteomics"].copy()
    r = r.merge(effects, left_on=["feature", "trait", "lead_snp"],
                right_on=["protein", "trait", "lead"], how="left", validate="1:1")
    if r.smr_beta.isna().any():
        raise ValueError("Provide SMR effects for every selected representative lead")
    lookup = a[a.omic_type.eq("proteomics")].set_index(["feature", "trait"])
    aligned = []
    for row in r.itertuples():
        g = row.feature
        if row.trait == "eGFR":
            event = lookup.loc[(g, "Kidney")]
            slope = lookup.loc[(g, "eGFR_Slope")]
            if event.q < .05 and slope.q < .05 and event.beta*slope.beta > 0:
                raise ValueError(f"Discordant kidney endpoints for {g}")
            aligned.append(-event.beta if event.q < .05 else slope.beta)
        else:
            aligned.append(lookup.at[(g, row.trait), "beta"])
    return r.assign(aligned_effect=aligned, same_sign=r.smr_beta*np.asarray(aligned) > 0)


def main(src, inputs, dest, status):
    if status not in ("provisional", "withheld"):
        raise ValueError("Choose withheld or provisional for the diabetes endpoint")
    if dest.exists() and any(dest.iterdir()):
        raise ValueError("Use a fresh output directory for each analysis")
    dest.mkdir(parents=True, exist_ok=True)
    (dest / "diabetes_status.txt").write_text(status + "\n")
    a = clinical(src, withhold=status == "withheld")
    leads = read(inputs / "leads.csv")
    if status == "withheld":
        leads = leads[leads.trait.ne("T2DM")].copy()
    loci, pairs = assign_tiers(leads, a)
    _, strict = assign_tiers(leads, a, .05)
    top = pairs[pairs.tier == 1].copy()
    strict = strict[strict.tier == 1]
    for key, table in [("lead_evidence", loci), ("tiers", pairs), ("tier1", top),
                       ("strict_heidi", strict), ("strict_hubs", hub_scores(strict))]:
        table.to_csv(dest / f"{key}.csv", index=False)
    a["genetic_trait"] = a.trait.replace({"eGFR_Slope": "eGFR", "Kidney": "eGFR"})
    keys = set(map(tuple, top[PAIR].values))
    a["tier1"] = [(m, t, g) in keys and q < .05 for m, t, g, q in
                  zip(a.omic_type, a.genetic_trait, a.feature, a.q)]
    a.to_csv(dest / "clinical.csv", index=False)
    if (inputs / "original.csv").exists():
        _, old = assign_tiers(leads, read(inputs / "original.csv"))
        compare = old[old.tier.eq(1)][PAIR].merge(top[PAIR], how="outer", on=PAIR, indicator=True)
        compare["status"] = compare.pop("_merge").map(
            {"left_only": "lost", "right_only": "gained", "both": "retained"})
        compare.to_csv(dest / "membership.csv", index=False)
    # Check dependence of eligibility on the T2DM trait without redefining cases.
    remaining = top[top.trait.ne("T2DM")]
    retained_hubs = hub_scores(remaining)
    retained_hubs.to_csv(dest / "hubs_without_diabetes_links.csv", index=False)
    hubs = hub_scores(top)
    folder = dest / "figure5"
    folder.mkdir(exist_ok=True)
    hubs.to_csv(folder / "hub_scores_multi_trait.csv", index=False)
    script = Path(__file__).resolve().parents[1]/"03_figures/figure5/5b/weight_perturbation.py"
    subprocess.run([sys.executable, str(script), str(dest)], check=True)
    directions = direction_table(a, top, read(inputs / "directions.csv"))
    directions.to_csv(dest / "directions.csv", index=False)
    external = read(inputs / "aric.csv")
    aric = aric_table(a, hubs, external, top)
    aric["requires_diabetes_link"] = (~aric.gene.isin(retained_hubs.protein) |
                                      aric.trait.eq(LABEL["T2DM"]))
    aric.to_csv(dest / "S43.csv", index=False)
    if status == "provisional":
        aric_table(a[a.trait.ne("T2DM")], retained_hubs, external, remaining).to_csv(
            dest / "eligible_without_diabetes_links.csv", index=False)
    # Build enrichment inputs from the exact Olink screens, retaining all markers.
    pathway = dest / "enrichment_inputs"
    pathway.mkdir(exist_ok=True)
    panel = a.loc[a.omic_type.eq("proteomics"), ["feature", "trait", "q", "beta"]].copy()
    panel.loc[panel.trait.ne("Kidney"), "beta"] = np.nan
    pieces = [panel]
    for key, name in [("egfr","Baseline_eGFR"), ("uacr","UACR")]:
        x = read(src / (key + "_olink.csv"))
        pieces.append(x[["feature", "q"]].assign(trait=name, feature=x.feature.str.upper()))
    pd.concat(pieces).sort_values(["trait", "feature"]).to_csv(pathway/"clinical.csv", index=False)
    leads[leads.omic_type.eq("proteomics")].to_csv(pathway/"protein_loci.csv", index=False)
    print(top.groupby("omic_type").feature.agg(["size", "nunique"]))
    print("Hubs, cross-domain, direction matches", len(hubs), (hubs.DD > 1).sum(),
          int(directions.same_sign.sum()))
    print("ARIC tests, sign matches, replications, Spearman", len(aric), int(aric.same.sum()),
          int(aric.replicates.sum()), aric.ukb_rank.corr(aric.aric_rank))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("screens", "inputs", "dest"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--diabetes-status", choices=["withheld", "provisional"], default="withheld")
    args = parser.parse_args()
    main(args.screens, args.inputs, args.dest, args.diabetes_status)
