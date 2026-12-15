import csv

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Patch

from data import LENGTH_BINS, LIBS, out, truth_stats
from textsize import sizes

WGS_COL, DET_COL = "#dcdbd5", "#2f2e2b"
TYPE = [("gain", "Gain", "#b5304a"), ("loss", "Loss", "#2a6fb5")]
CN = [("CN0", "CN 0", "#4b2e83"), ("CN1", "CN 1", "#a58fd0"), ("CN3", "CN 3", "#f2dd9b"), ("CN4", "CN 4", "#dcb43c"), ("CN5", "CN 5", "#a87e12"), ("CN6+", "CN 6 or more", "#64490a")]
LEN = [("<1 kb", "<1 kb", "#cde9e3"), ("1-10 kb", "1-10 kb", "#84c7ba"), ("10-100 kb", "10-100 kb", "#2f9488"), (">=100 kb", "100 kb or more", "#0f5c55")]
INK, GRID = "#0b0b0b", "#e6e5e0"
W, H = 13.6, 10.4
FS = sizes(W, 6.6)
plt.rcParams["font.family"] = ["Arial", "DejaVu Sans"]

values = []
for lib, name, panel in LIBS:
    s = truth_stats(lib, panel, wgs_only=True)
    rows = s["events"]
    v = dict(library=lib, name=name, wgs_events=s["wgs_events"], detectable_events=len(rows), detectable_percent=f'{100 * len(rows) / s["wgs_events"]:.1f}',
             out_of_capture=s["out_of_capture"], capture_gap=s["capture_gap"], collapsed=s["collapsed"],
             captured_bases_in_truth=f'{s["captured_bp_in_truth"] / s["captured_bp"]:.3f}')
    assert v["wgs_events"] - v["out_of_capture"] - v["capture_gap"] - v["collapsed"] == len(rows), lib
    for k, _, _ in TYPE:
        v[k] = sum(r[3] == k for r in rows)
    for k, _, _ in CN:
        v[k] = sum(int(r[4]) >= 6 if k == "CN6+" else int(r[4]) == int(k[2:]) for r in rows)
    for (k, _, _), (lo, hi) in zip(LEN, LENGTH_BINS):
        v[k] = sum(lo <= x < hi for x in s["lengths"])
    for group in (TYPE, CN, LEN):
        assert sum(v[k] for k, _, _ in group) == len(rows), (lib, group)
    values.append(v)
with open(out("figure_assessable_truth_values.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, values[0].keys())
    w.writeheader()
    w.writerows(values)


def clean(ax):
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color(INK)
    ax.tick_params(length=0, labelsize=FS["label"], colors=INK)
    ax.tick_params(axis="x", labelsize=FS["small"])
    ax.grid(axis="x", color=GRID, lw=0.7)
    ax.set_axisbelow(True)


fig = plt.figure(figsize=(W, H), facecolor="white")
gs = GridSpec(2, 3, figure=fig, height_ratios=[1, 1.08], left=0.15, right=0.975, top=1 - 0.65 / H, bottom=1.75 / H, hspace=0.58, wspace=0.14)
ys = list(range(len(values)))

ax = fig.add_subplot(gs[0, :])
xmax = max(v["wgs_events"] for v in values)
right = xmax * 1.30
for y, v in zip(ys, values):
    ax.barh(y, v["wgs_events"], height=0.62, color=WGS_COL, zorder=2)
    ax.barh(y, v["detectable_events"], height=0.62, color=DET_COL, zorder=3)
    ax.text(xmax * 1.02, y, f'{v["detectable_events"]} of {v["wgs_events"]}', ha="left", va="center", fontsize=FS["label"], color=INK)
    ax.text(xmax * 1.20, y, f'{v["detectable_percent"]}%', ha="left", va="center", fontsize=FS["title"], fontweight="bold", color=INK)
ax.set_xlim(0, right)
ax.set_xticks(range(0, 601, 100))
ax.set_ylim(len(values) - 0.5, -0.5)
ax.set_yticks(ys, [v["name"] for v in values])
ax.set_xlabel("WGS events", fontsize=FS["axis"], color=INK, x=xmax / 2 / right)
clean(ax)
ax.text(-0.012, 1.05, "A", transform=ax.transAxes, fontsize=FS["letter"], fontweight="bold", color=INK, ha="right")
ax.legend(handles=[Patch(facecolor=WGS_COL, label="All WGS events"), Patch(facecolor=DET_COL, label="Assessable")], loc="lower right", bbox_to_anchor=(1, 1.0), ncol=2,
          frameon=False, fontsize=FS["small"], handlelength=1, handletextpad=0.4, columnspacing=1, borderaxespad=0.2)

for col, (group, title, letter) in enumerate(zip((TYPE, CN, LEN), ("Type", "Copy number", "Length after trimming"), "BCD")):
    ax = fig.add_subplot(gs[1, col])
    for y, v in zip(ys, values):
        left = 0.0
        for k, _, c in group:
            n = v[k]
            if n:
                share = 100 * n / v["detectable_events"]
                ax.barh(y, share, left=left, height=0.62, color=c, edgecolor="white", linewidth=1.2, zorder=3)
                dark = sum(int(c[i:i + 2], 16) * w for i, w in ((1, 0.299), (3, 0.587), (5, 0.114))) < 140
                ax.text(left + share / 2, y, str(n), ha="center", va="center", fontsize=FS["small"], color="white" if dark else INK, zorder=4)
                left += share
    ax.set_xlim(0, 100)
    ax.set_xticks([0, 25, 50, 75, 100], ["0", "25", "50", "75", "100%"])
    ax.set_ylim(len(values) - 0.5, -0.5)
    ax.set_yticks(ys, [f'{v["name"]} (n = {v["detectable_events"]})' for v in values] if col == 0 else [""] * len(ys))
    ax.set_xlabel("Share of assessable events", fontsize=FS["axis"], color=INK)
    clean(ax)
    ax.set_title(title, loc="left", fontsize=FS["title"], fontweight="bold", color=INK, pad=8)
    ax.text(-0.03, 1.05, letter, transform=ax.transAxes, fontsize=FS["letter"], fontweight="bold", color=INK, ha="right")
    ax.legend(handles=[Patch(facecolor=c, label=l) for _, l, c in group], loc="upper center", bbox_to_anchor=(0.5, -0.23), ncol=(len(group) + 1) // 2 if len(group) > 2 else 2, frameon=False, fontsize=FS["small"],
              handlelength=1, handletextpad=0.4, columnspacing=0.9)
fig.savefig(out("figure_assessable_truth.png"), dpi=600)
fig.savefig(out("figure_assessable_truth.pdf"))
