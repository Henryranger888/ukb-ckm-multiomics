"""Reconcile the nine-trait aggregate coloc and SMR exports for assemble.py."""
import argparse
import csv
import math
import re
from collections import Counter
from pathlib import Path


TRAITS = ("BMI", "HDL", "LDL", "TG", "SBP", "DBP", "eGFR", "CAD", "T2DM")
LEAD = re.compile(r"([^_]+)_(.+)_chr(\d+)_(\d+)\.txt")
FIELDS = "omic_type trait feature chrom pos lead_snp pp_h4 smr_p heidi_p".split()


def probability(raw):
    value = float(raw)
    if not 0 <= value <= 1:
        raise ValueError(f"Invalid probability: {raw!r}")
    return value


def key_for(feature, chrom, pos):
    chrom, pos = int(chrom), int(pos)
    if not feature or chrom < 1 or pos < 1:
        raise ValueError("Missing feature or invalid GRCh37 position")
    return feature, chrom, pos


def in_mhc(key):
    return key[1] == 6 and 25_500_000 <= key[2] <= 34_000_000


def coloc_leads(path, layer):
    """Start with all eligible coloc leads. A missing SMR record is allowed."""
    groups = {trait: {} for trait in TRAITS}
    seen = set()
    suffix = "_cis_trunk.txt.gz" if layer == "p" else "_hg19.tsv"
    columns = ["trait_locus", "trait"] if layer == "p" else ["trait", "locus"]
    with path.open(encoding="utf-8-sig", newline="") as handle:
        header = next(handle).rstrip("\r\n").split("\t")
        if (len(header) != 14 or header[:3] != [layer + "gwas", *columns]
                or header[8] != "status" or header[-1] != "PP.H4"):
            raise ValueError(f"Unexpected coloc columns in {path.name}")
        for line, text in enumerate(handle, 2):
            row = text.rstrip("\r\n").split("\t")
            # The archived protein eGFR rows omit the redundant trait field.
            if layer == "p" and len(row) == 13 and row[1].startswith("eGFR_"):
                row.insert(2, "eGFR")
            if len(row) != 14:
                raise ValueError(f"Invalid row in {path.name} at line {line}")
            trait, locus = (row[2], row[1]) if layer == "p" else (row[1], row[2])
            if trait not in groups:
                raise ValueError(f"Unexpected trait: {trait}")
            seen.add(trait)
            if row[8] != "SUCCESS":
                continue
            pp = probability(row[-1])
            if pp <= .8:
                continue
            match = LEAD.fullmatch(locus)
            if not match or match[1].replace("logTG", "TG") != trait:
                raise ValueError(f"Unexpected locus: {locus}")
            feature = row[0].removesuffix(suffix)
            if layer == "p":
                feature = feature.upper()
            key = key_for(feature, match[3], match[4])
            if in_mhc(key):
                continue
            if key in groups[trait]:
                raise ValueError(f"Duplicate coloc lead: {trait} {key}")
            groups[trait][key] = match[2], pp
    if seen != set(TRAITS):
        raise ValueError(f"Missing traits: {set(TRAITS) - seen}")
    return groups


def match_smr(path, layer, leads, counts):
    """Keep at most one distinct successful result for each coloc lead."""
    name = "Gene" if layer == "p" else "Metabolite"
    columns = {name, "Chr", "Pos", "Coloc_Lead_SNP", "Coloc_PP.H4", "SMR_Status",
               "SMR_topSNP", "SMR_b_SMR", "SMR_se_SMR", "SMR_p_SMR", "SMR_p_HEIDI"}
    seen, results = set(), {}
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not columns.issubset(reader.fieldnames or []):
            raise ValueError(f"Unexpected SMR columns in {path.name}")
        for row in reader:
            pp = probability(row["Coloc_PP.H4"])
            if pp <= .8:
                continue
            counts["smr"] += 1
            feature = row[name].upper() if layer == "p" else row[name]
            key = key_for(feature, row["Chr"], row["Pos"])
            if in_mhc(key):
                counts["mhc"] += 1
                continue
            if key not in leads:
                raise ValueError(f"Unmatched SMR lead in {path.name}: {key}")
            snp, expected = leads[key]
            if row["Coloc_Lead_SNP"] != snp or not math.isclose(pp, expected, rel_tol=1e-10):
                raise ValueError(f"Inconsistent coloc metadata in {path.name}: {key}")
            if key in seen:
                counts["duplicates"] += 1
            seen.add(key)
            if row["SMR_Status"] != "SUCCESS":
                if row["SMR_p_SMR"] not in ("", "-", "NA"):
                    raise ValueError(f"Unexpected SMR status in {path.name}: {key}")
                continue
            heidi = row["SMR_p_HEIDI"]
            result = (probability(row["SMR_p_SMR"]),
                      None if heidi in ("", "-", "NA") else probability(heidi),
                      row["SMR_topSNP"], float(row["SMR_b_SMR"]), float(row["SMR_se_SMR"]))
            if results.setdefault(key, result) != result:
                raise ValueError(f"Conflicting SMR estimates in {path.name}: {key}")
    counts["absent"] += len(leads) - len(seen)
    counts["tested"] += len(results)
    counts["retained"] += len(leads)
    return results


def reported_p(value):
    # Match the reported numerical floor for values shown as <1E-300.
    return None if value is None else max(value, 1e-300)


def build(coloc, smr):
    rows = []
    for layer, panel in (("p", "proteomics"), ("m", "metabolomics")):
        counts = Counter()
        groups = coloc_leads(coloc / f"{layer}gwas_coloc_all_9traits.tsv", layer)
        for trait, leads in groups.items():
            results = match_smr(smr / f"{trait}_{layer}GWAS.tsv", layer, leads, counts)
            for key, (snp, pp) in sorted(leads.items()):
                values = results.get(key, (None, None))
                rows.append((panel, trait, *key, snp, pp, reported_p(values[0]), reported_p(values[1])))
        print(panel, " ".join(f"{k}={counts[k]}" for k in
              ("smr", "mhc", "duplicates", "absent", "retained", "tested")))
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--coloc", type=Path, required=True, help="Directory with both coloc exports")
    parser.add_argument("--smr", type=Path, required=True, help="Directory with 18 SMR TSV files")
    parser.add_argument("--out", type=Path, required=True, help="New leads.csv path")
    args = parser.parse_args()
    rows = build(args.coloc, args.smr)
    with args.out.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(FIELDS)
        writer.writerows(rows)
