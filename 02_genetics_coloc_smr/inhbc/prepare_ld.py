"""Prepare INHBC regional summary statistics and LD, and run pairwise LD pruning."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import pearsonr

# GRCh37, chromosome 12. Figure 4A uses a smaller interval than Figures 4B–C.
TSS = 57_828_543
REGION = (57_545_789, 58_522_642)
COLUMNS = {
    "inhbc": ["CHROM", "POS19", "rsid", "ALLELE0", "ALLELE1", "A1FREQ", "BETA"],
    "ldl": ["CHROM", "POS_b37", "rsID", "REF", "ALT", "POOLED_ALT_AF", "EFFECT_SIZE"],
    "egfr": ["CHR", "POS", "MarkerName", "REF", "ALT", "Freq_ALT", "BETA"],
}


def read_summary(folder, trait, out):
    cols = COLUMNS[trait] + ["SE", "N"]
    if trait == "egfr":
        cols.append("MAF")
    d = pd.read_csv(folder / f"{trait}.tsv", sep="\t", usecols=cols)
    names = ["chr", "pos", "rs", "a0", "a1", "af", "beta", "se", "n", "maf"]
    d = d.rename(columns=dict(zip(cols, names)))
    d = d.loc[(d.chr == 12) & ((d.pos - TSS).abs() <= 1_000_000)].copy()
    if d.empty or d.drop(columns="rs").isna().any().any() or (d.se <= 0).any():
        raise ValueError(f"Check chromosome, alleles and statistics in {trait}.tsv")

    # moloc uses the first record per rsID, before the position-based LD match.
    if "maf" not in d:
        d["maf"] = np.minimum(d.af, 1 - d.af)
    regional = d.loc[d.pos.between(*REGION), ["rs", "a0", "a1", "beta", "se", "maf", "n"]]
    regional.to_csv(out / f"{trait}_region.csv", index=False)

    d["key"] = [(p, *sorted((a, b))) for p, a, b in zip(d.pos, d.a0, d.a1)]
    d = d.loc[~d.key.duplicated(keep=False)].set_index("key")
    return d[["pos", "rs", "a1", "af", "beta", "se", "n"]].add_prefix(trait + "_")


def read_reference(prefix, keys):
    """Decode PLINK 1 SNP-major genotypes as counts of the BIM A1 allele."""
    with open(prefix + ".fam") as fam:
        n = sum(1 for _ in fam)
    width = (n + 3) // 4
    dosage = np.array([2., np.nan, 1., 0.])
    rows, genotypes = [], {}
    with open(prefix + ".bed", "rb") as bed, open(prefix + ".bim") as bim:
        if bed.read(3) != bytes([108, 27, 1]):
            raise ValueError("Expected a SNP-major PLINK BED file")
        for i, line in enumerate(bim):
            if not line.startswith(("12\t", "12 ")):
                continue
            _, rs, _, pos, a1, a2 = line.split()
            key = (int(pos), *sorted((a1, a2)))
            if key not in keys:
                continue
            if key in genotypes:
                raise ValueError(f"Duplicate reference variant at {pos}")
            bed.seek(3 + i * width)
            raw = np.frombuffer(bed.read(width), dtype=np.uint8)
            g = dosage[((raw[:, None] >> np.arange(0, 8, 2)) & 3).ravel()[:n]]
            if len(g) != n or not np.isfinite(g).all() or np.ptp(g) == 0:
                raise ValueError(f"Expected complete polymorphic reference genotypes at {pos}")
            genotypes[key] = g
            rows.append((key, rs, a1, g.mean() / 2))
    panel = pd.DataFrame(rows, columns=["key", "snp", "a1", "freq"]).set_index("key")
    return panel, genotypes


def match_reference(data, panel, genotypes, traits):
    d = data.join(panel, how="inner")
    keep = np.ones(len(d), dtype=bool)
    for t in traits:
        same = d[t + "_a1"] == d.a1
        d[t + "_beta"] *= np.where(same, 1, -1)
        d[t + "_af"] = np.where(same, d[t + "_af"], 1 - d[t + "_af"])
        keep &= (d[t + "_rs"] == d.snp) & (abs(d[t + "_af"] - d.freq) <= 0.10)
    d = d.loc[keep].sort_values("inhbc_pos").copy()
    if d.empty or d.snp.duplicated().any():
        raise ValueError("Expected unique reference rsIDs after matching")
    d["palindromic"] = [(a, b) in {("A", "T"), ("C", "G")} for _, a, b in d.index]
    ld = np.corrcoef(np.stack([genotypes[key] for key in d.index]))
    return d.reset_index(drop=True), ld


def prune(d, ld, trait):
    # Scatter plots use the pQTL effect allele for both coefficients.
    sign = np.where(d.inhbc_a1 == d.a1, 1, -1)
    protein, outcome = sign * d.inhbc_beta, sign * d[trait + "_beta"]
    orders = {
        "Ascending position": d.inhbc_pos,
        "Descending position": -d.inhbc_pos,
        "Descending |pQTL z|": -abs(d.inhbc_beta / d.inhbc_se),
        "Ascending A1 frequency": d.freq,
        "Descending A1 frequency": -d.freq,
    }
    sets = {"All matched": d.index, "Non-palindromic": d.index[~d.palindromic]}
    r2 = ld ** 2
    for group, indices in sets.items():
        for cutoff in (0.05, 0.10, 0.20):
            for order, values in orders.items():
                ranked = indices[np.argsort(values.to_numpy()[indices], kind="stable")]
                retained = []
                for j in ranked:
                    if not retained or r2[j, retained].max() < cutoff:
                        retained.append(j)
                r, p = pearsonr(protein.iloc[retained], outcome.iloc[retained])
                yield trait, group, len(indices), cutoff, order, len(retained), r, p


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("summaries", type=Path)
    parser.add_argument("bfile", help="European reference prefix without .bed, .bim or .fam")
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    traits = {t: read_summary(args.summaries, t, out) for t in COLUMNS}
    protein = traits["inhbc"]
    panel, genotypes = read_reference(args.bfile, set(protein.index))

    # S44A uses SNPs common to all three studies and the reference.
    shared = protein.join(traits["ldl"], how="inner").join(traits["egfr"], how="inner")
    shared = shared.loc[shared.inhbc_pos.between(*REGION)]
    d, ld = match_reference(shared, panel, genotypes, traits)
    d.to_csv(out / "matched.csv", index=False)
    pd.DataFrame(ld, index=d.snp, columns=d.snp).to_csv(out / "ld.csv.gz", float_format="%.12g")

    # Figure 4B–C and S44B use separate pairwise matches across the full cis region.
    unpruned, pruned = [], []
    for t in ("ldl", "egfr"):
        pair = protein.join(traits[t], how="inner")
        sign = np.where(pair.inhbc_a1 == pair[t + "_a1"], 1, -1)
        r, p = pearsonr(pair.inhbc_beta, sign * pair[t + "_beta"])
        unpruned.append((t, len(pair), r, p))
        d, ld = match_reference(pair, panel, genotypes, ("inhbc", t))
        pruned.extend(prune(d, ld, t))

    cols = ["trait", "set", "input", "r2", "order", "n", "r", "p_nominal"]
    pd.DataFrame(unpruned, columns=["trait", "n", "r", "p_nominal"]).to_csv(
        out / "unpruned.csv", index=False
    )
    pd.DataFrame(pruned, columns=cols).to_csv(out / "pruning.csv", index=False)


if __name__ == "__main__":
    main()
