"""Rebuild Figures S1, S5 and 6 from local aggregate inputs and check every adjusted test."""
from argparse import ArgumentParser
from pathlib import Path
import subprocess
import sys


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path, help="Folder with four input files, as listed in README.md")
    parser.add_argument("out", type=Path, help="Output folder for tables and figures")
    parser.add_argument("--dpi", type=int, default=600)
    args = parser.parse_args()
    here = Path(__file__).resolve().parent
    data, out = args.inputs.resolve(), args.out.resolve()
    for name in ("clinical.csv", "protein_loci.csv", "kegg_link_hsa_pathway.tsv", "kegg_list_pathway_hsa.tsv"):
        if not (data / name).is_file():
            parser.error(f"Missing {name}")
    out.mkdir(parents=True, exist_ok=True)
    py = [sys.executable, "-B"]
    r = ["Rscript", "--vanilla"]
    commands = [
        py + [here / "build_inputs.py", "--clinical", data / "clinical.csv", "--loci",
              data / "protein_loci.csv", "--out", out],
        r + [here / "overrepresentation.R", out, data],
        py + [here / "validate.py", out],
        r + [here / "overlap.R", out, str(args.dpi)],
        py + [here / "draw_figures.py", out, "--dpi", str(args.dpi)],
    ]
    for cmd in commands:
        subprocess.run(cmd, cwd=out, check=True)


if __name__ == "__main__":
    main()
