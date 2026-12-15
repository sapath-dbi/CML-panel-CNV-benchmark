import csv

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

from data import CALLERS, GRID, INK, out, results
from labels import place
from legend import group_legend
from textsize import sizes

F1_LEVELS = [0.1, 0.2, 0.3, 0.4, 0.5]
LABEL_Y = 0.93
BETTER, OTHER = "#0b5a3e", "#7d7c76"
plt.rcParams["font.family"] = ["Arial", "DejaVu Sans"]
plt.rcParams["pdf.fonttype"] = 42

single = {r["tool"]: r for r in results("pooled") if r["type"] == "all"}
with open(out("table_caller_pairs.csv"), encoding="utf-8", newline="") as fh:
    pairs = [r for r in csv.DictReader(fh) if r["Type"] == "all" and r["Precision"] != "NA"]
better = [r for r in pairs if r["F1 above both callers alone"] == "yes"]
better.sort(key=lambda r: -float(r["F1"]))

W, H = 8.6, 9.35
COLUMNS = (0.04, 0.378, 0.702)
FS = sizes(W)
fig, ax = plt.subplots(figsize=(W, H), facecolor="white")
fig.subplots_adjust(left=0.1, right=0.97, top=1 - 0.28 / H, bottom=1 - 6.02 / H)
xx, yy = np.meshgrid(np.linspace(1e-4, 0.5, 300), np.linspace(1e-4, 1.05, 300))
cs = ax.contour(xx, yy, 2 * xx * yy / (xx + yy), levels=F1_LEVELS, colors=INK, linewidths=0.9, linestyles="--", zorder=1)
ax.clabel(cs, fmt=lambda v: f"F1 {v:.1f}", fontsize=FS["small"], colors=INK, inline=True, manual=[(v * LABEL_Y / (2 * LABEL_Y - v), LABEL_Y) for v in F1_LEVELS])
for r in pairs:
    up = r in better
    ax.scatter(float(r["Recall"]), float(r["Precision"]), s=34 if up else 26, facecolors=BETTER if up else "white", edgecolors=BETTER if up else OTHER, linewidths=1.1, zorder=2 if not up else 4)
points = []
for tool, label, col, mark in CALLERS:
    r = single[tool]
    if r["precision"] is None:
        continue
    ax.scatter(r["recall"], r["precision"], s=120, marker=mark, facecolors=col, edgecolors="white", linewidths=0.8, zorder=5, clip_on=False)
    points.append((r["recall"], r["precision"], label))
ax.set_xlim(-0.01, 0.5)
ax.set_ylim(-0.03, 1.03)
ax.set_xticks([0, 0.1, 0.2, 0.3, 0.4, 0.5])
ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
others = [(float(r["Recall"]), float(r["Precision"]), "", 3.5) for r in pairs if r not in better]
named = place(ax, points, others=others + [(float(r["Recall"]), float(r["Precision"]), "", 3.5) for r in better], fontsize=FS["label"], color=INK)
place(ax, [(float(r["Recall"]), float(r["Precision"]), str(k)) for k, r in enumerate(better, start=1)], others=[p + (7,) for p in points] + others, avoid=named, radius=3.5, fontsize=FS["small"], color=INK,
      fontweight="bold")
ax.grid(color=GRID, lw=0.8)
ax.set_axisbelow(True)
ax.tick_params(length=0, labelsize=FS["label"], colors=INK)
ax.set_xlabel("Recall", fontsize=FS["axis"], color=INK)
ax.set_ylabel("Precision", fontsize=FS["axis"], color=INK)
for side in ("top", "right"):
    ax.spines[side].set_visible(False)
for side in ("left", "bottom"):
    ax.spines[side].set_color(INK)
y = group_legend(fig, [c for c in CALLERS if single[c[0]]["precision"] is not None], 0.5, 1 - 6.75 / H, (1, 3, 1), gap=0.03, ms=9, fontsize=FS["small"], wrap=True)
handles = [Line2D([], [], marker="o", ls="", mfc=BETTER, mec=BETTER, ms=6, label="Pair, F1 above both callers alone"),
           Line2D([], [], marker="o", ls="", mfc="white", mec=OTHER, mew=1.1, ms=6, label="Other pair")]
fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, y - 0.2 / H), ncol=2, frameon=False, fontsize=FS["small"], columnspacing=1.6, handletextpad=0.3, borderpad=0, borderaxespad=0)
top = y - 0.75 / H
rows = -(-len(better) // 3)
for k, r in enumerate(better):
    fig.text(COLUMNS[k // rows], top - (0.32 + 0.24 * (k % rows)) / H, f'{k + 1}', fontsize=FS["small"], fontweight="bold", color=INK, ha="right", va="center")
    fig.text(COLUMNS[k // rows] + 0.012, top - (0.32 + 0.24 * (k % rows)) / H, f'{r["Caller 1"]} + {r["Caller 2"]} ({float(r["F1"]):.2f})', fontsize=FS["small"], color=INK, va="center")
fig.text(0.028, top, "Pairs with an F1 above both callers alone, by F1", fontsize=FS["small"], fontweight="bold", color=INK, ha="left", va="center")
fig.savefig(out("figure_caller_pairs.png"), dpi=600)
fig.savefig(out("figure_caller_pairs.pdf"))
print(len(pairs), "pairs with calls;", len(better), "with an F1 above both callers alone")
