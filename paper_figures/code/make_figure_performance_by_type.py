import csv

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from data import CALLERS, GRID, INK, LIBS, SHORT, out, results
from labels import place
from legend import group_legend
from textsize import sizes

TYPES = [("gain", "Gains", "A"), ("loss", "Losses", "B")]
F1_LEVELS = [0.1, 0.2, 0.3, 0.4, 0.5]
LABEL_Y = 0.88
OVERALL = "All four cell lines"
W, H = 13.6, 10.6
FS = sizes(W)
plt.rcParams["font.family"] = ["Arial", "DejaVu Sans"]
plt.rcParams["pdf.fonttype"] = 42

P = {(r["tool"], r["type"]): r for r in results("pooled")}
L = {(r["tool"], r["type"], r["library"]): r for r in results("by_library")}
with open(out("figure_performance_by_type_values.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["caller", "type", "library", "assessable_truth_events", "TP", "FN", "calls", "FP", "precision", "recall", "f1"])
    for tool, label, _, _ in CALLERS:
        for t, _, _ in TYPES:
            sel = [L[(tool, t, lib)] for lib, _, _ in LIBS]
            for (lib, _, _), r in zip(LIBS, sel):
                w.writerow([label, t, SHORT[lib], r["assessable_truth_events"], r["TP"], r["FN"], r["calls"], r["FP"], "", "", ""])
            m = P[(tool, t)]
            w.writerow([label, t, OVERALL, m["TP"] + m["FN"], m["TP"], m["FN"], sum(r["calls"] for r in sel), m["FP"], "NA" if m["precision"] is None else f'{m["precision"]:.4f}',
                        f'{m["recall"]:.4f}', f'{m["f1"]:.4f}'])

fig = plt.figure(figsize=(W, H), facecolor="white")
gs = fig.add_gridspec(1, 2, wspace=0.2, left=0.072, right=0.985, top=1 - 0.75 / H, bottom=2.85 / H)
missing = {}
for b, (t, tname, letter) in enumerate(TYPES):
    ax = fig.add_subplot(gs[b])
    xx, yy = np.meshgrid(np.linspace(1e-4, 0.7, 300), np.linspace(1e-4, 1.05, 300))
    cs = ax.contour(xx, yy, 2 * xx * yy / (xx + yy), levels=F1_LEVELS, colors=INK, linewidths=0.9, linestyles="--", zorder=1)
    ax.clabel(cs, fmt=lambda v: f"F1 {v:.1f}", fontsize=FS["small"], colors=INK, inline=True, manual=[(v * LABEL_Y / (2 * LABEL_Y - v), LABEL_Y) for v in F1_LEVELS])
    shown = []
    for tool, label, col, mark in CALLERS:
        m = P[(tool, t)]
        if m["precision"] is None:
            missing.setdefault(t, []).append(label)
            continue
        ax.scatter(m["recall"], m["precision"], s=160, marker=mark, facecolors=col, edgecolors="white", linewidths=0.8, zorder=3, clip_on=False)
        shown.append((m["recall"], m["precision"], label))
    ax.set_xlim(-0.01, 0.65)
    ax.set_ylim(-0.08, 1.04)
    ax.set_xticks([0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6])
    ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    place(ax, sorted(shown, key=lambda p: -p[1]), fontsize=FS["label"], color=INK)
    ax.grid(color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(length=0, labelsize=FS["label"], colors=INK)
    ax.set_xlabel("Recall", fontsize=FS["axis"], color=INK)
    ax.set_ylabel("Precision", fontsize=FS["axis"], color=INK)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(INK)
    truth = P[("cnvkit", t)]["TP"] + P[("cnvkit", t)]["FN"]
    ax.text(-0.15, 1.055, letter, transform=ax.transAxes, fontsize=FS["letter"], fontweight="bold", color=INK, va="center")
    ax.text(-0.05, 1.055, f"{tname} ({truth} events)", transform=ax.transAxes, fontsize=FS["title"], fontweight="bold", color=INK, va="center")

group_legend(fig, CALLERS, 0.5, 1.75 / H, (1, 3, 1), gap=0.06, ms=12, fontsize=FS["small"], wrap=True)
fig.savefig(out("figure_performance_by_type.png"), dpi=600)
fig.savefig(out("figure_performance_by_type.pdf"))
for t, names in missing.items():
    print(t, "no calls of this type:", ", ".join(names))
