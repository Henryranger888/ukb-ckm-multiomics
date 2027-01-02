from pathlib import Path
from argparse import ArgumentParser
import numpy as np, pandas as pd, matplotlib as mpl

mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D

H = "ctsb inhbc inhbb gsta3 ncan angptl3 galnt2 cd300lg sdc1 lcat il1rn sdhb akr1c4".split()
INK, INK2, MUTED, GRID, REF = "#0b0b0b", "#52514e", "#8a897f", "#e7e6e1", "#3f3f3f"
COL = ["#eb6834", "#008300"]
MRK = ["s", "^"]
mpl.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.linewidth": 0.8,
        "axes.edgecolor": INK2,
        "xtick.color": INK2,
        "ytick.color": INK2,
        "text.color": INK,
        "axes.labelcolor": INK,
    }
)
parser = ArgumentParser(description="Supplementary Figure 3 medication sensitivity panels")
parser.add_argument("inputs", type=Path)
parser.add_argument("output", type=Path)
args = parser.parse_args()
args.output.mkdir(parents=True, exist_ok=True)
name = "D2_reclass_missed"


def get(label):
    return pd.read_csv(args.inputs / (label + "_unpenalized.csv")).set_index(
        "feature", verify_integrity=True
    )


primary = get("D0_primary")
alt = [get(name).reindex(primary.index), get("D3_excl_drugonly").reindex(primary.index)]
for z in alt:
    assert z.hr.notna().all() and len(z) == 2919
    print(
        "r(logHR)",
        z.beta.corr(primary.beta),
        "r(HR)",
        z.hr.corr(primary.hr),
        "max% hub",
        abs(100 * (z.hr / primary.hr - 1)).loc[H].max(),
    )
dpi = 160


def new_axes(left, bottom, width, height, w, h):
    fig = plt.figure(figsize=(w / dpi, h / dpi), dpi=dpi, facecolor="white")
    ax = fig.add_axes([left / w, bottom / h, width / w, height / h])
    return fig, ax


def save(fig, ax, letter):
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    bb = ax.get_tightbbox(renderer)
    margins = [bb.x0, bb.y0, fig.bbox.x1 - bb.x1, fig.bbox.y1 - bb.y1]
    print(letter, "margins at 160 dpi", np.round(margins, 1))
    assert min(margins) > 5 and not fig.texts
    fn = str(args.output / ("FigS3" + letter))
    fig.savefig(fn + ".png", dpi=600)
    fig.savefig(fn + ".pdf")
    plt.close(fig)


for i in range(2):
    fig, ax = new_axes(89, 74, 468.7, 468.7, 575, 556)
    lim = (0.44, 2.85)
    x = primary.hr
    y = alt[i].hr
    assert x.between(*lim).all() and y.between(*lim).all()
    ax.plot(lim, lim, ls=(0, (4, 3)), lw=0.8, color=MUTED, zorder=1)
    hb = x.index.isin(H)
    assert hb.sum() == 13
    ax.scatter(x[~hb], y[~hb], s=6, c="#c9c8c2", lw=0, alpha=0.6, zorder=2)
    ax.scatter(
        x[hb], y[hb], s=34, marker=MRK[i], facecolor=COL[i], edgecolor="white", lw=0.6, zorder=4
    )
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.minorticks_off()
    ticks = [0.5, 0.75, 1.0, 1.5, 2.0, 2.5]
    ax.set_xticks(ticks, labels=[str(x) for x in ticks], fontsize=8)
    ax.set_yticks(ticks, labels=[str(x) for x in ticks], fontsize=8)
    ax.axhline(1, color=GRID, lw=0.6, zorder=0)
    ax.axvline(1, color=GRID, lw=0.6, zorder=0)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    r = alt[i].beta.corr(primary.beta)
    rs = f"r = {r:.6f}" if r < 0.999999 else "r > 0.999999"
    ax.text(
        0.06,
        0.95,
        rs,
        transform=ax.transAxes,
        fontsize=9.5,
        fontweight="bold",
        va="top",
        color=INK,
    )
    ax.set_xlabel("Hazard ratio", fontsize=9.5)
    ax.set_ylabel("Hazard ratio, alternative", fontsize=9.5)
    save(fig, ax, "AB"[i])
fig, ax = new_axes(123, 76, 1033.5, 654.1, 1176, 742)
for i, h in enumerate(reversed(H)):
    row = primary.loc[h]
    lo, hi = np.exp(row.beta - 1.96 * row.se), np.exp(row.beta + 1.96 * row.se)
    assert lo > 0.6 and hi < 2.2
    ax.plot([lo, hi], [i, i], color=REF, lw=1.7, solid_capstyle="round", zorder=2)
    ax.plot(row.hr, i, "o", ms=6.5, color=REF, mec="white", mew=0.8, zorder=4)
    for j, z in enumerate(alt):
        ax.plot(
            z.at[h, "hr"],
            i + (j - 0.5) * 0.48,
            marker=MRK[j],
            ms=5.4,
            color=COL[j],
            mec="white",
            mew=0.5,
            zorder=5,
        )
    sig = row.p < 0.05 / 2919
    ax.text(
        0.605,
        i,
        h.upper(),
        ha="right",
        va="center",
        fontsize=9,
        fontweight="bold" if sig else "normal",
        color=INK if sig else INK2,
    )
ax.axvline(1.0, color=INK2, lw=0.9, ls=(0, (4, 3)), zorder=1)
ax.set_xscale("log")
ax.set_xlim(0.6, 2.2)
ax.minorticks_off()
ticks = [0.7, 0.8, 0.9, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0]
ax.set_xticks(ticks, labels=[str(x) for x in ticks], fontsize=8.5)
ax.set_ylim(-0.7, len(H) - 0.3)
ax.set_yticks([])
ax.set_xlabel("Hazard ratio per SD (95% CI, primary model)", fontsize=10)
for s in ("top", "right", "left"):
    ax.spines[s].set_visible(False)
handles = [Line2D([0], [0], marker="o", ls="none", ms=7, color=REF, mec="white", label="Primary")]
handles += [
    Line2D([0], [0], marker=MRK[j], ls="none", ms=6, color=COL[j], mec="white", label=lab)
    for j, lab in enumerate(["D2", "D3"])
]
ax.legend(
    handles=handles,
    loc="lower left",
    frameon=False,
    fontsize=8.5,
    ncol=3,
    handletextpad=0.3,
    columnspacing=1.0,
    bbox_to_anchor=(0.687, 0.017),
)
save(fig, ax, "C")
