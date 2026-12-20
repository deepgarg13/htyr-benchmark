#!/usr/bin/env python
"""49_figure3.py - Figure 3 from results/learning_curves_rebuilt.csv."""
import pathlib
import pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = pathlib.Path(__file__).resolve().parent.parent
cur = pd.read_csv(ROOT / "results" / "learning_curves_rebuilt.csv")

plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
                     "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titlelocation": "left", "axes.titleweight": "normal",
                     "xtick.direction": "out", "ytick.direction": "out",
                     "savefig.dpi": 400, "savefig.bbox": "tight",
                     "pdf.fonttype": 42, "ps.fonttype": 42})

HUE  = {"desc": "#8C8C8C", "morgan": "#1F5FA9"}
DASH = {"random": (0, (4, 2)), "scaffold": "solid"}
MARK = {"random": "o", "scaffold": "s"}
JIT  = {("desc","random"): 0.975, ("desc","scaffold"): 0.992,
        ("morgan","random"): 1.008, ("morgan","scaffold"): 1.025}

fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.1), sharey=True)
panels = [("human", axes[0], "Human: no resolvable trend", [15, 25, 35, 45, 60]),
          ("mushroom", axes[1], "Mushroom: fingerprints pass, descriptors fail",
           [50, 100, 200, 400, 700, 1300])]

for ds, ax, title, ticks in panels:
    for feat in ("desc", "morgan"):
        for split in ("random", "scaffold"):
            s = cur[(cur.dataset==ds)&(cur.features==feat)&(cur.split==split)].sort_values("n_train")
            if not len(s):
                continue
            ax.errorbar(s.n_train * JIT[(feat, split)], s.rho_mean, yerr=s.rho_sd,
                        color=HUE[feat], linestyle=DASH[split], marker=MARK[split],
                        markersize=3.4, linewidth=1.3, elinewidth=0.8, capsize=1.8,
                        alpha=0.95, zorder=3,
                        label=f"{'Morgan' if feat=='morgan' else 'descriptors'}, {split}")
    ax.axhline(0.30, color="#C04A1E", linewidth=0.9, linestyle=(0, (1, 2)), zorder=1)
    ax.set_xscale("log"); ax.set_xticks(ticks)
    ax.set_xticklabels([str(t) for t in ticks]); ax.minorticks_off()
    ax.set_title(title); ax.set_xlabel("Training compounds"); ax.margins(0.06)

axes[0].set_ylabel(r"Size-corrected Spearman $\rho$")
axes[0].set_ylim(-0.33, 0.90)
axes[0].text(0.02, 0.97, u"\u2191 higher = better", transform=axes[0].transAxes,
             ha="left", va="top", color="#6B6B6B", fontsize=8)

h, l = axes[1].get_legend_handles_labels()
h.append(Line2D([], [], color="#C04A1E", linewidth=0.9, linestyle=(0, (1, 2))))
l.append("gate criterion 0.30")
axes[1].legend(h, l, loc="lower right", frameon=False, fontsize=7,
               handlelength=2.4, borderaxespad=0.1, labelspacing=0.3)
for ax, letter, dx in ((axes[0], "a", -0.16), (axes[1], "b", -0.07)):
    ax.text(dx, 1.02, letter, transform=ax.transAxes, fontweight="bold",
            fontsize=10, ha="left", va="bottom")
fig.subplots_adjust(wspace=0.13)

out = ROOT / "results" / "figure3_learning_curves.png"
fig.savefig(out)
print(f"wrote {out}")
