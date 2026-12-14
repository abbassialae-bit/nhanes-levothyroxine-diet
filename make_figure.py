"""Two-panel figure of the main analysis. Run after analysis.py."""
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

HERE = Path(__file__).parent
R = pd.read_csv(HERE / "results" / "table2_diet_body.csv")
A = R[R["sample"] == "A. main"].reset_index(drop=True)
OB = pd.read_csv(HERE / "results" / "table3_obesity.csv")

plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 8,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titlelocation": "left", "savefig.dpi": 400, "savefig.bbox": "tight"})
DARK = "#1f4e79"

fig, axes = plt.subplots(2, 1, figsize=(5.2, 6.4), gridspec_kw={"height_ratios": [4, 16], "hspace": 0.45},
                         sharex=False)


def forest(ax, d, labels, xlim):
    y = np.arange(len(d))[::-1]
    ax.axvline(0, color="#6B6B6B", lw=0.8, zorder=0)
    for yi, (_, r) in zip(y, d.iterrows()):
        sig = r["q (FDR within sample)"] < 0.05
        ax.errorbar(r["% difference (adjusted)"], yi,
                    xerr=[[r["% difference (adjusted)"] - r["CI95 low"]], [r["CI95 high"] - r["% difference (adjusted)"]]],
                    fmt="o", color=DARK, mfc=DARK if sig else "white", mec=DARK, ms=5, lw=1.2)
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.set_xlim(*xlim)
    ax.margins(y=0.06)


body = A[A.domain == "body"]
forest(axes[0], body, ["Energy intake, kcal/day", "Energy intake, kcal/kg", "Body mass index",
                       "Waist circumference"], (-12, 12))
axes[0].set_title("Heavier, without eating more")
axes[0].set_xlabel("Difference vs untreated adults (%)")

nut = A[A.domain == "nutrient"]
forest(axes[1], nut, [o.split(" (")[0] for o in nut.outcome], (-35, 60))
axes[1].set_title("Diet composition does not differ")
axes[1].set_xlabel("Difference in nutrient density, per 1,000 kcal (%)")

for ax, letter in [(axes[0], "a"), (axes[1], "b")]:
    ax.text(-0.42, 1.02, letter, transform=ax.transAxes, fontweight="bold", fontsize=10, va="bottom")
handles = [Line2D([], [], marker="o", color=DARK, mfc=DARK, ls="", ms=5, label="q < 0.05 (FDR)"),
           Line2D([], [], marker="o", color=DARK, mfc="white", ls="", ms=5, label="q ≥ 0.05")]
fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.55, 0.035), ncol=2, frameon=False)
fig.savefig(HERE / "figure_diet.png")
print("saved figure_diet.png")
