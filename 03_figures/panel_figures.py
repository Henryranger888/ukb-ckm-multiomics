"""Draw association, hub and genomic panels from the assembled results."""
from argparse import ArgumentParser
from pathlib import Path
import string
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.path import Path as Curve
from matplotlib.patches import PathPatch
import numpy as np
import pandas as pd

plt.rcParams.update({"pdf.fonttype": 42, "font.family": "DejaVu Sans", "font.size": 9,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.linewidth": .6, "xtick.major.width": .6, "ytick.major.width": .6,
                     "text.color": "#16293d", "axes.labelcolor": "#16293d"})
BLUE, RED, GREY, INK = "#256698", "#BC392C", "#B7C4CF", "#16293D"
COLORS = dict(Metabolic=BLUE, Cardiovascular=RED, Kidney="#00836D")
TRAITS = ["eGFR", "CAD", "SBP", "DBP", "T2DM", "BMI", "LDL", "HDL", "TG"]
COL = dict(zip(TRAITS, [COLORS["Kidney"]] + [RED]*3 + [BLUE]*5))
NAMES = dict(T2DM="Type 2 diabetes", TG="Triglycerides", HDL="HDL-C", LDL="LDL-C",
             eGFR_Slope="eGFR slope", Kidney="Kidney event", egfr="Baseline eGFR", uacr="UACR")


def save(fig, folder, name, provisional=False):
    if provisional:
        fig.text(.5, .013, "Provisional   •   UKB diabetes linkage pending", ha="center",
                 color="#914B12", fontsize=9)
    fig.savefig(folder/(name+".pdf"), metadata={"CreationDate": None})
    fig.savefig(folder/(name+".png"), dpi=300)
    plt.close(fig)


def volcano(data, keys, ncol, dest, name, provisional):
    nrow = len(keys) // ncol
    fig = plt.figure(figsize=(13, 6.3*nrow+.5))
    grid = fig.add_gridspec(nrow, ncol, wspace=.36, hspace=.32, left=.067, right=.983,
                            top=1-.55/(6.3*nrow+.5), bottom=1.25/(6.3*nrow+.5))
    for j, key in enumerate(keys):
        layout = grid[j // ncol, j % ncol].subgridspec(2, 1, hspace=.45)
        for row, panel in enumerate(("proteomics", "metabolomics")):
            ax = fig.add_subplot(layout[row])
            if not row:
                ax.text(0, 1.20, f"{string.ascii_uppercase[j]}    {NAMES.get(key, key)}",
                        transform=ax.transAxes, weight="bold", fontsize=12)
            f = data[(data.trait == key) & (data.omic_type == panel)].copy()
            x, y = f.beta, -np.log10(f.p.clip(lower=1e-300))
            passed = f.q < .05
            mask = f.tier1.eq(True)
            if (mask & ~passed).any() or not len(x):
                raise ValueError("Missing screen or incorrect panel highlight")
            ax.axvline(0, color="#9EAEBE", lw=.6)
            if passed.any():
                ax.axhline(y[passed].min(), color=INK, ls=(0, (3, 2)), lw=.65)
            for select, color, size in [(~passed, GREY, 6), (passed & ~mask, BLUE, 8),
                                         (mask, RED, 15)]:
                ax.scatter(x[select], y[select], s=size, color=color, alpha=.77,
                           lw=.2, edgecolors="white", rasterized=False)
            labels = {"CAD": {"GDF15": (.49,.79), "PCSK9": (.4,.39)},
                      "Kidney": {"INHBB":(.42,.39), "INHBC":(.40,.23)},
                      "eGFR_Slope": {"GSTA3":(.43,.46),"INHBC":(.53,.27)},
                      "T2DM":{"CTSB":(.25,.29),"TSPAN8":(.53,.34)}}
            if not row:
                for gene, pos in labels.get(key, {}).items():
                    match = f.feature.eq(gene)
                    if match.sum() == 1:
                        ax.annotate(gene, (x[match].iloc[0], y[match].iloc[0]), xytext=pos,
                                    textcoords="axes fraction", fontsize=7.8, ha="center",
                                    xycoords="data", color=INK, weight="bold",
                                    arrowprops=dict(arrowstyle="-", lw=.6, color=INK),
                                    bbox=dict(fc="white", ec="none", pad=.5, alpha=.86))
            ax.set_ylim(-.028*y.max(), 1.21*y.max())
            ax.set_xlim(-1.10*abs(x).max(), 1.10*abs(x).max())
            ax.locator_params(axis="x", nbins=4)
            ax.locator_params(axis="y", nbins=4)
            ax.tick_params(labelsize=8, length=2.7)
            label = "NMR" if row else "Olink"
            ax.text(.02, .98, f"{label}     {sum(passed):,} / {len(f):,}", size=8.3,
                    transform=ax.transAxes, ha="left", va="top", weight="bold")
            if j % ncol == 0:
                ax.set_ylabel("−log₁₀(P)")
            ax.set_xlabel("log HR per SD" if key in ("CAD", "T2DM", "Kidney") else "β per SD",
                          labelpad=1, fontsize=8.5)
    legend = [Line2D([], [], marker="o", color="none", markeredgewidth=0,
                     markerfacecolor=c, label=lab) for c, lab in
              [(GREY, "q ≥ 0.05"), (BLUE, "q < 0.05"), (RED, "Tier 1 with endpoint q < 0.05")]]
    fig.legend(handles=legend, ncol=3, loc="lower center", bbox_to_anchor=(.5,.42/fig.get_figheight()),
               frameon=False)
    fig.text(.5, .31/fig.get_figheight(), "Counts show associations with q < 0.05. Dashed lines mark "
             "the panel threshold. Values of −log₁₀(P) are capped at 300.", ha="center", size=8)
    save(fig, dest, name, provisional)


def hubs_plot(hubs, prot, dest, provisional):
    fig, (a,b) = plt.subplots(1, 2, figsize=(11, 6.7))
    fig.subplots_adjust(wspace=.4, left=.11, right=.955, top=.89, bottom=.19)
    y = np.arange(len(hubs))
    genes = hubs.protein.tolist()
    links = prot[prot.feature.isin(genes)]
    traits = [x for x in TRAITS if x in set(links.trait)]
    pos = np.linspace(0, len(y)-1, len(traits))
    for r in links.itertuples():
        i, j = genes.index(r.feature), pos[traits.index(r.trait)]
        curve = Curve([(0, i), (.4, i), (.55, j), (1, j)],
                      [Curve.MOVETO] + [Curve.CURVE4]*3)
        a.add_patch(PathPatch(curve, fill=False, edgecolor=COL[r.trait], alpha=.64,
                              lw=.7 + .38*np.sqrt(-np.log10(r.smr_p))))
    a.scatter(np.zeros(len(y)), y, s=7*hubs.Hub, color=INK, zorder=5)
    a.scatter(np.ones(len(pos)), pos, s=85, color=[COL[t] for t in traits], zorder=5)
    for t, j in zip(traits, pos):
        a.text(1.06, j, t, va="center", color=COL[t], weight="bold")
    a.set_xlim(-.07,1.30)
    a.set_xticks([])
    a.spines[:].set_visible(False)
    a.tick_params(axis="y", length=0)
    left = np.zeros(len(y))
    for domain, color in COLORS.items():
        b.barh(y, hubs[domain], left=left, color=color, height=.63, label=domain)
        left += hubs[domain].values
    for i, score in enumerate(hubs.Hub):
        b.text(score+.25,i,f"{score:.2f}",va="center",fontsize=8)
    b.set_xlim(0, hubs.Hub.max()*1.17)
    b.set_xlabel("Hub score")
    b.legend(frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(.45,-.1))
    for ax, title in [(a,"A    Tier 1 connections"),(b,"B    Contributions by domain")]:
        ax.set_yticks(y,genes)
        ax.set_ylim(len(y)-.4,-.6)
        ax.set_title(title, loc="left", weight="bold", pad=14)
    save(fig,dest,"Figure_5AB",provisional)


def genome(prot, dest, provisional):
    # GRCh37 primary chromosome lengths in Mb.
    lengths = np.array([249.251,243.200,198.023,191.155,180.916,171.116,159.139,
                        146.365,141.214,135.535,135.007,133.852,115.170,107.350,
                        102.531,90.355,81.195,78.078,59.129,63.026,48.130,51.305])
    start = np.r_[0., np.cumsum(lengths)]
    fig, ax = plt.subplots(figsize=(13,5.8))
    fig.subplots_adjust(bottom=.19, top=.89, left=.08, right=.975)
    for i in range(0,22,2):
        ax.axvspan(start[i],start[i+1],color="#EFF3F6",lw=0)
    ax.set_yticks(range(len(TRAITS)),TRAITS)
    ax.set_xticks(start[:-1]+lengths/2,range(1,23))
    ax.tick_params(length=0,pad=5)
    ax.grid(axis="y", lw=.6,color="white")
    for row in prot.itertuples():
        x = start[int(row.chrom)-1] + row.pos / 1e6
        y = TRAITS.index(row.trait)
        label_trait = {"INHBB":"eGFR", "INHBC":"eGFR", "GSTA3":"eGFR", "NCAN":"DBP"}
        if label_trait.get(row.feature) == row.trait:
            ax.annotate(row.feature, (x,y), xytext=(0,7), textcoords="offset points",
                        ha="center", fontsize=8, weight="bold", color=COL[row.trait])
        ax.scatter(x, y, s=24+6*np.sqrt(-np.log10(row.smr_p)), color=COL[row.trait],
                   alpha=.75,edgecolors="white",linewidths=.6,zorder=3)
    ax.set_xlim(-18,start[-1]+18)
    ax.set_ylim(len(TRAITS)-.55,-.55)
    ax.set_xlabel("Chromosome  (GRCh37)",labelpad=10)
    ax.set_title(f"Tier 1 protein associations by colocalization lead   ·   {len(prot)} links",
                 loc="left",weight="bold",pad=12)
    save(fig,dest,"Figure_7",provisional)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    for arg in ("screens", "tables", "dest"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    args.dest.mkdir(exist_ok=True,parents=True)
    frames = [pd.read_csv(args.tables/"clinical.csv")]
    for trait in ["egfr","uacr"]:
        for panel, label in [("olink","proteomics"),("nmr","metabolomics")]:
            f = pd.read_csv(args.screens/f"{trait}_{panel}.csv")
            frames.append(f.assign(trait=trait,omic_type=label,tier1=False))
    data = pd.concat(frames, ignore_index=True)
    provisional = (args.tables/"diabetes_status.txt").read_text().strip() != "verified"
    volcano(data,["egfr","uacr","SBP","DBP","LDL","HDL","TG","BMI"],4,args.dest,"Figure_2",False)
    volcano(data,["eGFR_Slope","Kidney","CAD","T2DM"],4,args.dest,"Figure_3",provisional)
    top = pd.read_csv(args.tables/"tier1.csv")
    prot = top[top.omic_type.eq("proteomics")]
    hubs = pd.read_csv(args.tables/"figure5/hub_scores_multi_trait.csv")
    hubs_plot(hubs,prot,args.dest,provisional)
    genome(prot,args.dest,provisional)
