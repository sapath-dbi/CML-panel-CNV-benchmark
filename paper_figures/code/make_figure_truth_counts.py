import csv

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

from data import LENGTH_BINS, LIBS, out, truth_stats
from textsize import sizes

TYPE = [("gain", "Gain", "#eb6834"), ("loss", "Loss", "#2a78d6")]
CN = [("CN0", "CN 0", "#14508f"), ("CN1", "CN 1", "#8fbbe6"), ("CN3", "CN 3", "#f3c6ae"), ("CN4", "CN 4", "#e6905f"), ("CN5", "CN 5", "#c9602b"), ("CN6+", "CN 6 or more", "#8a3d14")]
LEN = [("<1 kb", "<1 kb", "#d4e8df"), ("1-10 kb", "1-10 kb", "#8cc9b0"), ("10-100 kb", "10-100 kb", "#3f9f7d"), (">=100 kb", "100 kb or more", "#17634a")]
INK, GRID = "#0b0b0b", "#e6e5e0"
W, H = 13.6, 6.3
FS = sizes(W, 6.6)
plt.rcParams["font.family"] = ["Arial", "DejaVu Sans"]

values = []
for lib, name, panel in LIBS:
    s = truth_stats(lib, panel)
    rows = s["events"]
    v = dict(library=lib, name=name, input_events=s["wgs_events"], out_of_capture=s["out_of_capture"], capture_gap=s["capture_gap"],
             collapsed=s["collapsed"], scored_events=len(rows), captured_bases_in_truth=f'{s["captured_bp_in_truth"] / s["captured_bp"]:.3f}')
    assert v["input_events"] - v["out_of_capture"] - v["capture_gap"] - v["collapsed"] == len(rows), lib
    for k, _, _ in TYPE:
        v[k] = sum(r[3] == k for r in rows)
    for k, _, _ in CN:
        v[k] = sum(int(r[4]) >= 6 if k == "CN6+" else r[4] == k[2:] for r in rows)
    for (k, _, _), (lo, hi) in zip(LEN, LENGTH_BINS):
        v[k] = sum(lo <= x < hi for x in s["lengths"])
    for group in (TYPE, CN, LEN):
        assert sum(v[k] for k, _, _ in group) == len(rows), (lib, group)
    values.append(v)
with open(out("figure_truth_counts_values.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, values[0].keys())
    w.writeheader()
    w.writerows(values)

fig, axes = plt.subplots(1, 3, figsize=(W, H), sharey=True, sharex=True, facecolor="white")
ys = list(range(len(values)))
xmax = max(v["scored_events"] for v in values)
for ax, group, title, letter in zip(axes, (TYPE, CN, LEN), ("Type", "Copy number", "Length after trimming"), "ABC"):
    for y, v in zip(ys, values):
        left = 0
        for k, _, col in group:
            n = v[k]
            if n:
                ax.barh(y, n, left=left, height=0.62, color=col, edgecolor="white", linewidth=1.2, zorder=3)
                dark = sum(int(col[i:i + 2], 16) * w for i, w in ((1, 0.299), (3, 0.587), (5, 0.114))) < 140
                ax.text(left + n / 2, y, str(n), ha="center", va="center", fontsize=FS["small"], color="white" if dark else INK, zorder=4)
                left += n
    ax.set_title(title, loc="left", fontsize=FS["title"], fontweight="bold", color=INK, pad=8)
    ax.text(-0.03, 1.05, letter, transform=ax.transAxes, fontsize=FS["letter"], fontweight="bold", color=INK, ha="right")
    ax.set_xlim(0, xmax + 1)
    ax.set_ylim(len(values) - 0.5, -0.5)
    ax.set_yticks(ys, [v["name"] for v in values])
    ax.set_xlabel("Truth events", fontsize=FS["axis"], color=INK)
    ax.grid(axis="x", color=GRID, lw=0.7)
    ax.set_axisbelow(True)
    ax.tick_params(length=0, labelsize=FS["label"], colors=INK)
    ax.tick_params(axis="x", labelsize=FS["small"])
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color(INK)
    ax.legend(handles=[Patch(facecolor=c, label=l) for _, l, c in group], loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=(len(group) + 1) // 2 if len(group) > 2 else 2, frameon=False, fontsize=FS["small"], handlelength=1, handletextpad=0.4, columnspacing=1)
fig.subplots_adjust(left=0.095, right=0.985, top=1 - 0.65 / H, bottom=1.75 / H, wspace=0.11)
fig.savefig(out("figure_truth_counts.png"), dpi=600)
fig.savefig(out("figure_truth_counts.pdf"))
