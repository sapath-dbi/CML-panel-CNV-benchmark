import csv

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from data import CALLERS, GRID, INK, out
from textsize import sizes

LABEL_OFFSET = {"SavvyCNV": (0, 13, "center"), "CNV-Z": (0, -14, "center"), "exomeCopy": (-2, -14, "center"), "panelcn.MOPS": (10, 1, "left"), "ClinCNV": (-10, 0, "right"),
                "CODEX2": (10, 0, "left"), "DECoN": (-10, -1, "right"), "ExomeDepth": (10, 1, "left"), "Control-FREEC": (0, -14, "center"), "Manta": (0, 13, "center"),
                "CNVkit": (-10, 0, "right"), "DELLY": (-10, 0, "right")}
plt.rcParams["font.family"] = ["Arial", "DejaVu Sans"]
plt.rcParams["pdf.fonttype"] = 42

usage = {r["tool"]: r for r in csv.DictReader(open(out("table_usage.csv"), encoding="utf-8"))}

W, H = 6.4, 4.5
FS = sizes(W)
fig, ax = plt.subplots(figsize=(W, H), facecolor="white")
for _, label, col, mark in CALLERS:
    t, m = float(usage[label]["wall_min"]), float(usage[label]["peak_GiB"])
    ax.scatter(t, m, s=130, marker=mark, color=col, edgecolors="white", linewidths=0.9, zorder=3, clip_on=False)
    dx, dy, ha = LABEL_OFFSET[label]
    ax.annotate(label, (t, m), xytext=(dx, dy), textcoords="offset points", ha=ha, va="center", fontsize=FS["label"], color=INK, zorder=4)
ax.set_xscale("log")
ax.set_xlim(0.5, 20)
ax.set_xticks([0.5, 1, 2, 5, 10, 20], ["0.5", "1", "2", "5", "10", "20"])
ax.minorticks_off()
ax.set_ylim(0, 2.75)
ax.set_yticks([0, 0.5, 1, 1.5, 2, 2.5])
ax.grid(color=GRID, lw=0.8)
ax.set_axisbelow(True)
ax.tick_params(length=0, labelsize=FS["label"], colors=INK)
ax.set_xlabel("Wall time (min)", fontsize=FS["axis"], color=INK)
ax.set_ylabel("Peak memory (GiB)", fontsize=FS["axis"], color=INK)
for side in ("top", "right"):
    ax.spines[side].set_visible(False)
for side in ("left", "bottom"):
    ax.spines[side].set_color(INK)
fig.subplots_adjust(left=0.11, right=0.97, top=0.96, bottom=0.13)
fig.savefig(out("figure_resources.png"), dpi=600)
fig.savefig(out("figure_resources.pdf"))
