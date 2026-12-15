import csv

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from data import AQUA, BLUE, CALLERS, GRID, GROUPS, INK, LIBS, ORANGE, SHORT, out, results
from labels import PLATE
from legend import group_legend
from textsize import sizes

W, H = 13.6, 15.4
FS = sizes(W)
F1_LEVELS = [0.1, 0.2, 0.3, 0.4, 0.5]
LABEL_Y = 0.88
RMAX = 1.0
OVERALL = "All four cell lines"
plt.rcParams["font.family"] = ["Arial", "DejaVu Sans"]
plt.rcParams["pdf.fonttype"] = 42


GREEN = LinearSegmentedColormap.from_list("f1", ["#f3f8f4", "#c2e6d2", "#1baf7a", "#0b5e3f"])
F1_MAX, BAR_MAX = 0.5, 1.0
TINTS = {"r": "#f7c4a8", "p": "#b9d4f4", "f": "#b2e0ca"}


def recall(r):
    return r["TP"] / (r["TP"] + r["FN"])


def precision(r):
    return r["TP"] / (r["TP"] + r["FP"]) if r["TP"] + r["FP"] else None


def f1(r):
    return 2 * r["TP"] / (2 * r["TP"] + r["FP"] + r["FN"])


def lum(c):
    r, g, b = [v / 12.92 if v <= 0.04045 else ((v + 0.055) / 1.055) ** 2.4 for v in to_rgb(c)]
    return 0.2126 * r + 0.7152 * g + 0.0722 * b


def inks(c):
    return "white" if lum(c) < 0.187 else INK


P = {r["tool"]: r for r in results("pooled") if r["type"] == "all"}
L = {(r["tool"], r["library"]): r for r in results("by_library") if r["type"] == "all"}
stats = []
for tool, label, col, mark in CALLERS:
    r = P[tool]
    stats.append(dict(tool=tool, label=label, col=col, mark=mark, sel=[L[(tool, lib)] for lib, _, _ in LIBS], tp=r["TP"], fn=r["FN"], fp=r["FP"], p=r["precision"], r=r["recall"], f=r["f1"]))
stats.sort(key=lambda s: -s["f"])
TRUTH = stats[0]["tp"] + stats[0]["fn"]

with open(out("figure_overall_performance_values.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["caller", "library", "assessable_truth_events", "TP", "FN", "calls", "FP", "precision", "recall", "f1"])
    for s in stats:
        for (lib, _, _), r in zip(LIBS, s["sel"]):
            w.writerow([s["label"], SHORT[lib], r["assessable_truth_events"], r["TP"], r["FN"], r["calls"], r["FP"], "NA" if precision(r) is None else f"{precision(r):.4f}",
                        f"{recall(r):.4f}", f"{f1(r):.4f}"])
        w.writerow([s["label"], OVERALL, s["tp"] + s["fn"], s["tp"], s["fn"], sum(r["calls"] for r in s["sel"]), s["fp"], "NA" if s["p"] is None else f'{s["p"]:.4f}',
                    f'{s["r"]:.4f}', f'{s["f"]:.4f}'])

fig = plt.figure(figsize=(W, H), facecolor="white")
TOP, LOW = 1 - 0.45 / H, 1 - 5.8 / H
ax = fig.add_axes([0.9 / W, TOP - 4.4 / H, 4.4 / W, 4.4 / H])
xx, yy = np.meshgrid(np.linspace(1e-4, 0.5, 300), np.linspace(1e-4, 1.05, 300))
cs = ax.contour(xx, yy, 2 * xx * yy / (xx + yy), levels=F1_LEVELS, colors=INK, linewidths=0.9, linestyles="--", zorder=1)
ax.clabel(cs, fmt=lambda v: f"F1 {v:.1f}", fontsize=FS["small"], colors=INK, inline=True, manual=[(v * LABEL_Y / (2 * LABEL_Y - v), LABEL_Y) for v in F1_LEVELS])
shown = [s for s in stats if s["p"] is not None]
for s in shown:
    ax.scatter(s["r"], s["p"], s=170, marker=s["mark"], facecolors=s["col"], edgecolors="white", linewidths=0.8, zorder=3, clip_on=False)
ax.set_xlim(-0.01, 0.5)
ax.set_ylim(-0.08, 1.04)
ax.set_xticks([0, 0.1, 0.2, 0.3, 0.4, 0.5])
ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
SPOTS = {"Manta": (0.025, 1.0, "left", "center"), "SavvyCNV": (0.07, 0.632, "center", "bottom"), "ExomeDepth": (0.1, 0.4, "center", "top"),
         "DECoN": (0.165, 0.54, "left", "center"), "ClinCNV": (0.165, 0.43, "left", "center"), "DELLY": (0.085, 0.04, "right", "center"),
         "Control-FREEC": (0.205, 0.14, "right", "center"), "exomeCopy": (0.255, 0.16, "left", "center"), "panelcn.MOPS": (0.24, -0.005, "center", "top"),
         "CNVkit": (0.41, 0.0, "center", "top")}
for s in shown:
    x, y, ha, va = SPOTS[s["label"]]
    ax.annotate(s["label"], (s["r"], s["p"]), xytext=(x, y), ha=ha, va=va, fontsize=FS["label"], color=INK, zorder=6, bbox=PLATE, annotation_clip=False,
                arrowprops=dict(arrowstyle="-", color=INK, lw=0.7, shrinkA=1, shrinkB=7) if s["label"] == "ExomeDepth" else None)
ax.grid(color=GRID, lw=0.8)
ax.set_axisbelow(True)
ax.tick_params(length=0, labelsize=FS["label"], colors=INK)
ax.set_xlabel("Recall", fontsize=FS["axis"], color=INK)
ax.set_ylabel("Precision", fontsize=FS["axis"], color=INK)
for side in ("top", "right"):
    ax.spines[side].set_visible(False)
for side in ("left", "bottom"):
    ax.spines[side].set_color(INK)
fig.text(0.1 / W, 1 - 0.15 / H, "A", fontsize=FS["letter"], fontweight="bold", color=INK, va="top")

hx = fig.add_axes([7.5 / W, LOW, 6.05 / W, TOP - LOW])
area = hx.get_position()
N = len(LIBS)
UNIT, CELL, BLEN = 0.82, 0.94, 0.66
LX = list(range(N))
BX, END = [N + 0.2, N + 1.25, N + 2.62], N + 3.4
for i, s in enumerate(stats):
    hx.add_patch(plt.Rectangle((-0.26, i + 0.04), 0.16, 0.92, facecolor=s["col"], edgecolor="none", clip_on=False))
    hx.text(-0.34, i + 0.5, s["label"], ha="right", va="center", fontsize=FS["label"], color=INK)
    for x, r in zip(LX, s["sel"]):
        bg = GREEN(min(f1(r) / F1_MAX, 1))
        hx.add_patch(plt.Rectangle((x, i + 0.04), CELL, 0.92, facecolor=bg, edgecolor="none"))
        hx.text(x + CELL / 2, i + 0.5, f"{f1(r):.2f}", ha="center", va="center", fontsize=FS["small"], fontweight="bold", color=inks(bg))
    for x, key in zip(BX, ("r", "p", "f")):
        hx.plot([x, x], [i + 0.1, i + 0.9], color="#cfcec8", lw=0.7)
        if s[key] is None:
            hx.text(x + 0.06, i + 0.5, "NA", ha="left", va="center", fontsize=FS["small"], color=INK)
            continue
        length = s[key] / BAR_MAX * BLEN
        hx.add_patch(plt.Rectangle((x, i + 0.22), length, 0.56, facecolor=TINTS[key], edgecolor="none"))
        hx.text(x + length + 0.06, i + 0.5, f"{s[key]:.2f}", ha="left", va="center", fontsize=FS["small"], color=INK)
for x, (lib, _, _), r in zip(LX, LIBS, stats[0]["sel"]):
    hx.text(x + CELL / 2, -1.15, SHORT[lib], ha="center", va="center", fontsize=FS["small"], fontweight="bold", color=INK)
    hx.text(x + CELL / 2, -0.4, f'n = {r["assessable_truth_events"]}', ha="center", va="center", fontsize=FS["small"], color=INK)
hx.text((LX[0] + LX[-1] + CELL) / 2, -2.75, "F1 per cell line", ha="center", va="center", fontsize=FS["axis"], fontweight="bold", color=INK)
for x, name in zip(BX, ("Recall", "Precision", "F1")):
    hx.text(x, -1.15, name, ha="left", va="center", fontsize=FS["small"], fontweight="bold", color=INK)
hx.text((BX[0] + END) / 2, -2.75, "Overall", ha="center", va="center", fontsize=FS["axis"], fontweight="bold", color=INK)
hx.text((BX[0] + END) / 2, -1.95, f"n = {TRUTH}", ha="center", va="center", fontsize=FS["small"], color=INK)
span = area.width * W / UNIT
hx.set_xlim(-0.05, span - 0.05)
hx.set_ylim(len(stats) + 0.1, -3.2)
hx.axis("off")
x_fig = lambda x: area.x0 + area.width * (x + 0.05) / span
cax = fig.add_axes([x_fig(LX[0] + 0.3), area.y0 - 0.3 / H, x_fig(LX[2] + 0.5) - x_fig(LX[0] + 0.3), 0.1 / H])
cb = fig.colorbar(plt.cm.ScalarMappable(cmap=GREEN, norm=plt.Normalize(0, F1_MAX)), cax=cax, orientation="horizontal", ticks=[0, 0.25, 0.5])
cb.outline.set_visible(False)
cb.ax.tick_params(length=0, labelsize=FS["small"], colors=INK, pad=3)
cb.ax.set_xticklabels(["0.0", "0.25", "0.5"])
cax.text(-0.04, 0.5, "F1", transform=cax.transAxes, ha="right", va="center", fontsize=FS["small"], color=INK)
fig.legend(handles=[Patch(facecolor=c, label=g.replace(" read-depth", "\nread-depth")) for g, c in GROUPS], loc="upper left", bbox_to_anchor=(9.95 / W, area.y0 - 0.15 / H), frameon=False, fontsize=FS["small"],
           handlelength=1.0, handleheight=0.9, labelspacing=0.25, borderaxespad=0)
fig.text(5.55 / W, 1 - 0.15 / H, "B", fontsize=FS["letter"], fontweight="bold", color=INK, va="top")

radius, cx, cy = 2.75, 7.75, 4.1
rx = fig.add_axes([(cx - radius) / W, (cy - radius) / H, 2 * radius / W, 2 * radius / H], projection="polar")
n = len(stats)
th = np.linspace(0, 2 * np.pi, n, endpoint=False)
rx.set_theta_offset(np.pi / 2)
rx.set_theta_direction(-1)
rx.set_ylim(0, RMAX)
rx.set_yticks([0.2, 0.4, 0.6, 0.8, 1.0])
rx.set_yticklabels([])
rx.set_xticks(th)
rx.set_xticklabels([])
rx.grid(color="#d9d8d2", lw=0.9)
rx.spines["polar"].set_color("#d9d8d2")
for v in (0.2, 0.4, 0.6, 0.8, 1.0):
    rx.text(th[0] - 3 * np.pi / n, v, f"{v:.1f}", fontsize=FS["small"], color=INK, ha="center", va="center", bbox=dict(fc="white", ec="none", pad=1.2))
SERIES = (("p", BLUE, "Precision"), ("r", ORANGE, "Recall"), ("f", AQUA, "F1"))
for key, col, _ in SERIES:
    v = np.array([np.nan if s[key] is None else s[key] for s in stats])
    ok = ~np.isnan(v)
    rx.plot(np.append(th, th[0]), np.append(v, v[0]), color=col, lw=2.2, zorder=3)
    rx.fill(th[ok], v[ok], color=col, alpha=0.13, zorder=2)
    rx.scatter(th[ok], v[ok], s=42, color=col, edgecolors="white", linewidths=0.8, zorder=4, clip_on=False)
for t, s in zip(th, stats):
    anchor = (t, RMAX * 1.24)
    rx.annotate(s["label"], anchor, xytext=(0, 13), textcoords="offset points", ha="center", va="center", fontsize=FS["label"], fontweight="bold", color=INK,
                annotation_clip=False, bbox=dict(boxstyle="round,pad=0.32", fc="white", ec=s["col"], lw=2))
    for dx, (key, col, _) in zip((-42, 0, 42), SERIES):
        rx.annotate("NA" if s[key] is None else f"{s[key]:.2f}", anchor, xytext=(dx, -16), textcoords="offset points", ha="center", va="center", fontsize=FS["small"], color=INK, annotation_clip=False,
                    bbox=dict(boxstyle="round,pad=0.18", fc=TINTS[key], ec="none"))
fig.legend(handles=[Line2D([], [], color=c, lw=2.4, marker="o", mec="white", ms=7.5, label=l) for _, c, l in SERIES], loc="upper left", bbox_to_anchor=(11.25 / W, 7.65 / H), frameon=False,
           fontsize=FS["label"])
group_legend(fig, [(s["tool"], s["label"], s["col"], s["mark"]) for s in stats], 0.1 / W, 5.9 / H, (1, 1, 1), layout="column", gap=0.2 / H, ms=12, fontsize=FS["small"], wrap=True)
fig.text(0.1 / W, 7.9 / H, "C", fontsize=FS["letter"], fontweight="bold", color=INK, va="top")
fig.savefig(out("figure_overall_performance.png"), dpi=600)
fig.savefig(out("figure_overall_performance.pdf"))
for s in stats:
    print(s["label"], s["tp"], s["fn"], s["fp"], "NA" if s["p"] is None else round(s["p"], 4), round(s["r"], 4), round(s["f"], 4))
