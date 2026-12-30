"""Draw measured-panel enrichment and the row-by-trait SMR heatmap."""
from argparse import ArgumentParser
from math import ceil
from pathlib import Path
import textwrap

import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd

mpl.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
    "font.size": 13, "text.color": "#191919", "axes.labelcolor": "#191919",
    "xtick.color": "#343434", "ytick.color": "#242424", "pdf.fonttype": 42,
    "mathtext.fontset": "dejavusans", "axes.unicode_minus": True, "savefig.facecolor": "white",
})
COLORS = {"BP": "#227AAB", "MF": "#E57819", "KEGG": "#278944"}
DOMAINS = {"Kidney": "#258861", "Cardiovascular": "#DF4143", "Metabolism": "#397DD1"}
TRAITS = ["eGFR", "CAD", "SBP", "DBP", "BMI", "T2DM", "LDL", "HDL", "TG"]
Q05 = -np.log10(.05)


def plot_legend(fig, y, scale, counts, size):
    keys = [Line2D([], [], marker="o", color=c, linestyle="", markersize=size * .76)
            for c in COLORS.values()]
    labels = ["GO:BP", "GO:MF", "KEGG"]
    keys.append(Line2D([], [], linestyle="--", color="#6C7379", linewidth=1.4))
    labels.append("q = 0.05")
    keys.append(Line2D([], [], linestyle=""))
    labels.append("Gene count")
    for n in counts:
        keys.append(Line2D([], [], marker="o", color="#282828", linestyle="",
                           markersize=np.sqrt(scale * n)))
        labels.append(str(n))
    leg = fig.legend(keys, labels, loc="center", bbox_to_anchor=(.5, y), frameon=False,
                     ncol=len(labels), handletextpad=.4, columnspacing=1.1,
                     handlelength=1.65, fontsize=size)
    leg.get_texts()[4].set_fontweight("bold")


def term_labels(labels, width):
    result = []
    for s in labels:
        label = s[0].upper() + s[1:]
        result.append(textwrap.fill(label, width=width, break_long_words=False, break_on_hyphens=False))
    return result


def dots(ax, z, rows, xmax, ticks, scale, wrap, font):
    y = np.arange(len(z))[::-1] + (rows - len(z)) / 2
    ax.set_xlim(0, xmax)
    ax.set_ylim(-.55, rows - .45)
    ax.set_xticks(ticks)
    ax.set_yticks(y, term_labels(z.Description, wrap))
    ax.tick_params(axis="both", length=0, pad=7, labelsize=font)
    ax.set_axisbelow(True)
    ax.grid(axis="x", color="#DFE3E6", linewidth=.75)
    ax.axvline(Q05, color="#6C7379", linewidth=1.2, ls=(0, (3, 3)), zorder=1)
    for side, spine in ax.spines.items():
        spine.set_color("#CDD1D3")
        spine.set_visible(side in ("left", "bottom"))
    if z.empty:
        ax.text(.5, .5, "No terms with q < 0.05", ha="center", va="center",
                transform=ax.transAxes, fontsize=font)
    else:
        strength = -np.log10(z["p.adjust"].to_numpy())
        ax.hlines(y, 0, strength, color="#8C9399", linewidth=1.15)
        ax.scatter(strength, y, s=scale * z.Count, c=z.Ontology.map(COLORS),
                   zorder=3, edgecolors="none", clip_on=False)


def s5_data(df):
    z = df.loc[df.Analysis.eq("S5") & df.Background.eq("Panel") & df["p.adjust"].lt(.05)]
    return z.sort_values(["p.adjust", "pvalue", "ID"]).groupby("Group").head(5).copy()


def fig6_data(df):
    z = df.loc[df.Analysis.eq("6A") & df.Background.eq("Panel")]
    best = z.sort_values(["p.adjust", "pvalue", "ID"]).drop_duplicates(["Group", "Ontology"])
    return best.sort_values(["Group", "p.adjust", "pvalue", "ID"]).copy()


def draw_s5(z, counts):
    fig = plt.figure(figsize=(18, 8.1))
    fig.text(.5, .935, "Functional enrichment of proteins associated with incident kidney events",
             ha="center", va="center", fontsize=23, fontweight="bold")
    groups = {"All": "All associated proteins", "Higher": "Higher risk", "Lower": "Lower risk"}
    # Use a common scale for all three groups.
    peak = max(2, -np.log10(z["p.adjust"].min()))
    step = max(1, ceil(peak / 5))
    xmax = max(3, ceil(peak * 1.085 / step) * step)
    scale = 4.8
    for i, (group, title) in enumerate(groups.items()):
        left = .011 + i * .330
        fig.text(left + .159, .833, f"{title} (n = {counts[group]:,})",
                 ha="center", va="center", fontsize=18, fontweight="bold")
        ax = fig.add_axes([left + .164, .231, .145, .547])
        subset = z[z.Group == group]
        dots(ax, subset, 5, xmax, np.arange(0, xmax + .1, step), scale, 24, 14.2)
        # Give exact adjusted P values near the cutoff, where the lollipop
        # ends can overlap the reference line on a shared horizontal scale.
        for y, q in zip(ax.get_yticks(), subset["p.adjust"]):
            if .005 <= q < .05 and xmax >= 5:
                ax.annotate(f"q = {q:.4f}", (-np.log10(q), y), xytext=(10, 0),
                            textcoords="offset points", va="center", fontsize=12.3,
                            color="#3E464C", bbox=dict(fc="white", ec="none", pad=.8))
    fig.text(.5, .145, r"$-\log_{10}$(BH-adjusted $P$)", fontsize=16, ha="center", va="center")
    plot_legend(fig, .061, scale, [5, 25, 100, 175], 14)
    return fig


def heatmap(fig, tables):
    cells = pd.read_csv(tables / "6B_cells.csv")
    proteins = pd.read_csv(tables / "6B_proteins.csv")
    count = len(proteins)
    lookup = {(r.trait, r.feature): r for r in cells.itertuples()}
    maps = {True: LinearSegmentedColormap.from_list("pass", ["#FAC3AA", "#A50F15"]),
            False: LinearSegmentedColormap.from_list("fail", ["#D6E6F4", "#4D7FAF"])}
    norm = Normalize(0, 50, clip=True)
    left, bottom, width, height = .012, .141, .898, .319
    ax = fig.add_axes([left, bottom, width, height])
    ax.set_xlim(-4.15, count)
    ax.set_ylim(len(TRAITS), 0)
    ax.set_axis_off()
    for row, trait in enumerate(TRAITS):
        domain = "Kidney" if row == 0 else ("Cardiovascular" if row < 4 else "Metabolism")
        ax.add_patch(Rectangle((-4.15, row), 4, 1, fc=DOMAINS[domain], ec="white", lw=1))
        ax.text(-2.15, row + .5, {"HDL": "HDL-C", "LDL": "LDL-C"}.get(trait, trait),
                fontsize=11.7, color="white", fontweight="bold", ha="center", va="center")
        for col, protein in enumerate(proteins.feature):
            rec = lookup.get((trait, protein))
            color = "#F2F3F4"
            if rec is not None:
                strength = -np.log10(max(rec.smr_p, 1e-300))
                color = maps[rec.pass_heidi](norm(strength))
            ax.add_patch(Rectangle((col, row), 1, 1, facecolor=color, edgecolor="white", linewidth=.43))
    for col, rec in enumerate(proteins.itertuples()):
        hub = rec.n_traits > 1
        ax.text(col + .5, len(TRAITS) + .122, "\n".join(rec.feature), fontsize=11.8,
                linespacing=.90, ha="center", va="top", clip_on=False,
                fontweight="bold" if hub else "normal", color="#B11B27" if hub else "#373D41")
    xcenter = .954
    fig.text(xcenter, .481, r"$-\log_{10}(P_{\mathrm{SMR}})$", fontsize=11.8, ha="center", va="center")
    for passed, y in [(False, .324), (True, .141)]:
        fig.text(xcenter, y + .127, "HEIDI " + ("pass" if passed else "fail"),
                 fontsize=11.8, fontweight="bold", ha="center", va="center")
        cax = fig.add_axes([xcenter - .017, y, .012, .102])
        cb = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=maps[passed]), cax=cax,
                          ticks=[0, 25, 50], drawedges=False)
        cb.ax.set_yticklabels(["0", "25", "≥50"])
        cb.ax.tick_params(length=0, pad=4, labelsize=10.4)
        cb.outline.set_visible(False)


def draw_six(z, counts, tables):
    fig = plt.figure(figsize=(16.75, 11.58))
    fig.text(.011, .956, "A", ha="left", va="center", fontsize=36)
    fig.text(.011, .496, "B", ha="left", va="center", fontsize=36)
    message = ("No term met q < 0.05 against the measured protein panel"
               if z["p.adjust"].min() >= .05 else "Enrichment against the measured protein panel")
    fig.text(.5, .962, message, ha="center", va="center", fontsize=18.6, fontweight="bold")
    plot_legend(fig, .915, 34, [1, 3, 6], 13)
    groups = {"Kidney": "Kidney", "Cardiovascular": "Cardiovascular",
              "Metabolism": "Metabolic", "Cross_trait": "Multi-trait"}
    peak = max(1.4, -np.log10(z["p.adjust"].min()) * 1.15)
    step = .5 if peak <= 2.5 else ceil(peak / 4)
    xmax = max(1.5, step * ceil(peak / step))
    for i, (group, title) in enumerate(groups.items()):
        left = .008 + i * .246
        fig.text(left + .12, .852, f"{title} (n = {counts[group]})",
                 ha="center", va="center", fontsize=16.3, fontweight="bold")
        ax = fig.add_axes([left + .14, .597, .09, .218])
        dots(ax, z[z.Group == group], 3, xmax, np.arange(0, xmax + .1, step), 34, 22, 12.3)
    fig.text(.5, .53, r"$-\log_{10}$(BH-adjusted $P$)", fontsize=15.1, ha="center", va="center")
    heatmap(fig, tables)
    return fig


def main():
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("out", type=Path)
    ap.add_argument("--dpi", default=600, type=int)
    args = ap.parse_args()
    tables = args.out / "tables"
    figures = args.out / "figures"
    figures.mkdir(exist_ok=True, parents=True)
    df = pd.read_csv(tables / "all_tests.csv.gz")
    groups = pd.read_csv(tables / "input_groups.csv")
    counts = groups.groupby("Group").size()
    s5 = s5_data(df)
    six = fig6_data(df)
    pd.concat([s5, six]).to_csv(tables / "displayed_terms.csv", index=False)
    for name, fig in [("Supplementary_Figure_5", draw_s5(s5, counts)),
                      ("Figure_6", draw_six(six, counts, tables))]:
        fig.savefig(figures / f"{name}.pdf", metadata={"CreationDate": None})
        fig.savefig(figures / f"{name}.png", dpi=args.dpi)
        plt.close(fig)


if __name__ == "__main__":
    main()
