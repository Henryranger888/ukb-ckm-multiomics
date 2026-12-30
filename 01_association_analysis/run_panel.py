"""Run panel screens from protected, prepared marker matrices."""
import argparse
from pathlib import Path
import pyarrow.parquet as pq
import pyarrow as pa
from ukb_models import run

SCREENS = {}
for index, trait in enumerate(("bmi", "hdl", "ldl", "tg", "sbp", "dbp", "slope",
                               "cad", "t2dm", "kidney_event")):
    for offset, panel in enumerate(("olink", "nmr")):
        key = f"S{2*index + 1 + offset}"
        SCREENS[key] = (key, panel, trait)
for panel in ("olink", "nmr"):
    for trait in ("egfr", "uacr"):
        SCREENS[trait + "_" + panel] = ("baseline_" + panel, panel, trait)
SCREENS.update(S39base=("S15", "olink", "cad_egfr_subset"), S39egfr=("S15", "olink", "cad_egfr"),
               S40p=("S19", "olink", "kidney_no_ckd"), S40m=("S20", "nmr", "kidney_no_ckd"))


def screen(key, source, dest):
    prefix, panel, trait = SCREENS[key]
    names = (source / (panel + "_features.txt")).read_text().splitlines()
    data = pq.read_table(source / (prefix + ".parquet")).to_pandas(split_blocks=True)
    if panel == "nmr" and "smoking_status" in data:
        data.drop(columns=["smoking_status"], inplace=True)
    result = run(data, names, panel, trait, fast=True)
    print(key, panel, trait, result.n.min(), result.n.max(),
          int(result.events.iloc[0]) if "events" in result else "-", int((result.q < .05).sum()),
          flush=True)
    result.to_csv(dest / (key + ".csv"), index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("dest", type=Path)
    parser.add_argument("tables", nargs="*", metavar="TABLE")
    args = parser.parse_args()
    pa.set_cpu_count(2)
    args.dest.mkdir(parents=True, exist_ok=True)
    for table in args.tables or SCREENS:
        if table not in SCREENS:
            parser.error(f"Unknown table {table}")
        screen(table, args.source, args.dest)
