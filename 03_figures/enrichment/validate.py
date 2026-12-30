"""Independently verify denominators, contributor sets, tails and BH-adjusted P values."""
from argparse import ArgumentParser
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, hypergeom


def check_results(tables):
    a = pd.read_csv(tables / "all_tests.csv.gz")
    groups = pd.read_csv(tables / "input_groups.csv")
    mapping = pd.read_csv(tables / "protein_mapping.csv", dtype=str).dropna()
    bg = pd.read_csv(tables / "background_genes.csv", dtype={"ENTREZID": str})
    summary = pd.read_csv(tables / "summary.csv")
    keys = ["Analysis", "Group", "Background", "Ontology"]
    summaries = summary.set_index(keys)
    observed = set()
    if a.duplicated(keys + ["ID"]).any() or not summaries.index.is_unique:
        raise ValueError("Duplicate term or summary record")
    supported = {}
    for g, names in groups.groupby(["Analysis", "Group"]):
        m = mapping[mapping.SYMBOL.isin(names.protein)]
        supported[g] = m.set_index("ENTREZID").SYMBOL.to_dict()
    for idx, t in a.groupby(keys):
        observed.add(idx)
        gene_id = supported[idx[:2]]
        universe = bg.loc[bg.Ontology.eq(idx[3])]
        if idx[2] == "Panel":
            universe = universe[universe.Panel]
        reference = set(universe.ENTREZID)
        target = set(gene_id).intersection(reference)
        x, n = t.GeneRatio.str.split("/", expand=True).astype(int).to_numpy().T
        y, N = t.BgRatio.str.split("/", expand=True).astype(int).to_numpy().T
        np.testing.assert_array_equal(x, t.Count)
        np.testing.assert_array_equal(n, len(target))
        np.testing.assert_array_equal(N, len(reference))
        if y.min() < 10 or y.max() > 500 or x.min() < 1:
            raise ValueError(f"Term size out of bounds in {idx}")
        np.testing.assert_allclose(hypergeom.sf(x - 1, N, y, n), t.pvalue, rtol=1e-9, atol=1e-100)
        np.testing.assert_allclose((x / n) / (y / N), t.fold_enrichment, rtol=1e-10)
        np.testing.assert_allclose(false_discovery_control(t.pvalue), t["p.adjust"], rtol=1e-9, atol=1e-100)
        record = summaries.loc[idx]
        if record.n_tested != len(t) or record.n_q05 != t["p.adjust"].lt(.05).sum():
            raise ValueError(f"Incorrect number of tests or significant terms in {idx}")
        for ids, names, k in zip(t.geneID, t.gene_symbols, t.Count):
            contributors = set(str(ids).split("/"))
            if len(contributors) != k or not contributors <= target:
                raise ValueError(f"Unexpected contributors in {idx}")
            if set(names.split("/")) != {gene_id[g] for g in contributors}:
                raise ValueError(f"Symbol mismatch in {idx}")
    if observed != set(summaries[summaries.n_tested.gt(0)].index):
        raise ValueError("Incomplete test families")
    if set(a[a.Background.eq("Panel")].Ontology) != {"BP", "MF", "KEGG"}:
        raise ValueError("Missing measured-panel collection")
    # Keep numeric denominators separately for readers whose spreadsheet software
    # interprets short ratios like 2/8 as dates.
    a[["n_query", "n_background", "term_background"]] = np.column_stack([
        a.GeneRatio.str.split("/").str[1].astype(int),
        a.BgRatio.str.split("/").str[1].astype(int),
        a.BgRatio.str.split("/").str[0].astype(int)])
    for (fig, universe), rows in a.groupby(["Analysis", "Background"]):
        rows.to_csv(tables / f"{fig}_{universe}.csv", index=False)
    return f"Checked all {len(a):,} terms in {len(observed)} independent BH families."


def check_sets(tables):
    m = pd.read_csv(tables / "S1_membership.csv").set_index("feature")
    q = pd.read_csv(tables / "clinical_q_and_kidney_logHR.csv").set_index("feature")
    groups = pd.read_csv(tables / "input_groups.csv")
    membership = {
        "baseline_kidney": q.Baseline_eGFR.lt(.05) & q.UACR.lt(.05),
        "longitudinal_kidney": q.eGFR_Slope.lt(.05) & q.Kidney.lt(.05),
        "lipids": q.HDL.lt(.05) & q.LDL.lt(.05) & q.TG.lt(.05),
        "blood_pressure": q.SBP.lt(.05) & q.DBP.lt(.05),
    }
    expected = pd.DataFrame(membership).astype(int)
    expected["n_groups"] = expected.sum(axis=1)
    pd.testing.assert_frame_equal(m, expected)
    events = q[q.Kidney.lt(.05)]
    for name, subset in {"All": events, "Higher": events[events.Kidney_logHR > 0],
                         "Lower": events[events.Kidney_logHR < 0]}.items():
        if set(subset.index) != set(groups.loc[groups.Group.eq(name), "protein"]):
            raise ValueError(f"Incorrect {name} event group")
    cells = pd.read_csv(tables / "6B_cells.csv")
    if (cells.duplicated(["trait", "feature"]).any() or not cells.smr_p.lt(.05).all()
            or not cells.pp_h4.gt(.8).all() or cells.heidi_p.isna().any()
            or not (cells.pass_heidi == cells.heidi_p.gt(.01)).all()):
        raise ValueError("Check lead selection for 6B")
    for c in cells.itertuples():
        row = q.loc[c.feature]
        passed = (min(row.eGFR_Slope, row.Kidney) if c.trait == "eGFR" else row[c.trait]) < .05
        if not passed:
            raise ValueError("Clinical support missing from 6B")
    links = cells[cells.pass_heidi]
    groups_a = groups[groups.Analysis == "6A"].set_index("protein")
    if not groups_a.index.is_unique or set(groups_a.index) != set(links.feature):
        raise ValueError("6A membership mismatch")
    for name, entries in links.groupby("feature"):
        label = "Cross_trait" if len(entries) > 1 else entries.domain.iloc[0]
        if groups_a.at[name, "Group"] != label:
            raise ValueError(f"Inconsistent grouping of {name}")
    return (f"Checked {len(m):,} panel proteins, {len(events):,} kidney event associations, "
            f"{len(links)} Tier 1 links and {len(cells) - len(links)} HEIDI failures.")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    tables = parser.parse_args().out / "tables"
    log = [check_sets(tables), check_results(tables)]
    (tables / "validation.txt").write_text("\n".join(log) + "\n", encoding="utf-8")
    print("\n".join(log))


if __name__ == "__main__":
    main()
