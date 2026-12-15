import bisect
import csv
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch, Rectangle

from data import GAIN_COLOR, LOSS_COLOR, PANELS, TOOLS, TRUTH, array_events, bench, out, tsv
from textsize import sizes

LIBS = [("BV173_V1", "BV173", "V1", "BV173"), ("K562_V1", "K562", "V1", "K562"), ("KCL22_V1", "KCL22", "V1", "KCL22"),
        ("OM9_22_V1", "OM9;22", "V1", "OM9_22")]
ORDER = {f"chr{i}": i for i in range(1, 23)}
ORDER.update({"chrX": 23, "chrY": 24})
SURFACE, INK = "#f4f3ef", "#0b0b0b"
W = 7.2
FS = sizes(W)
COLORS = [SURFACE, LOSS_COLOR, GAIN_COLOR, "#858579"]
LEGEND = [(1, "Loss"), (2, "Gain"), (3, "Gain and loss in the same region")]
plt.rcParams["font.family"] = ["Arial", "DejaVu Sans"]
plt.rcParams["pdf.fonttype"] = 42


def regions(panel):
    by = {}
    for c, s, e, *_ in tsv(PANELS, panel + ".bed"):
        if c in ORDER:
            by.setdefault(c, []).append((int(s) + 1, int(e)))
    out = []
    for ch in sorted(by, key=ORDER.get):
        merged = []
        for a, b in sorted(by[ch]):
            if merged and a <= merged[-1][1] + 1:
                merged[-1][1] = max(merged[-1][1], b)
            else:
                merged.append([a, b])
        out += [(ch, a, b) for a, b in merged]
    return out


def reference(*parts):
    return [(c[0], int(c[1]), int(c[2]), c[3]) for c in tsv(*parts) if c[0] in ORDER]


def calls(lib, tool):
    src = tsv(bench(lib, tool), "input.tsv")
    return [(c[0], int(c[1]), int(c[2]), c[3]) for c in src if c[0] in ORDER and c[3] in ("gain", "loss")]


def level(kind):
    return 1 if kind == "loss" else 2


def row_state(events, n, index):
    gain, loss = np.zeros(n, int), np.zeros(n, int)
    for ch, s, e, kind in events:
        if ch not in index:
            continue
        base, starts, ends = index[ch]
        i, j = bisect.bisect_left(ends, s), bisect.bisect_right(starts, e)
        if j > i:
            target = loss if kind == "loss" else gain
            target[base + i:base + j] = np.maximum(target[base + i:base + j], level(kind))
    state = np.where(gain > 0, gain, loss)
    state[(gain > 0) & (loss > 0)] = 3
    return state


def spread(wanted, gap):
    blocks = []
    for i, x in enumerate(wanted):
        blocks.append([x - i * gap, 1])
        while len(blocks) > 1 and blocks[-2][0] > blocks[-1][0]:
            m, n = blocks.pop()
            blocks[-1] = [(blocks[-1][0] * blocks[-1][1] + m * n) / (blocks[-1][1] + n), blocks[-1][1] + n]
    shift = [m for m, n in blocks for _ in range(n)]
    return [m + i * gap for i, m in enumerate(shift)]


panels = []
for lib, title, panel, line in LIBS:
    regs = regions(panel)
    index, pos = {}, 0
    for ch in sorted({r[0] for r in regs}, key=ORDER.get):
        sub = [r for r in regs if r[0] == ch]
        index[ch] = (pos, [r[1] for r in sub], [r[2] for r in sub])
        pos += len(sub)
    refs = [("WGS", reference(TRUTH, f"{line}.truth.tsv"))]
    if os.path.isfile(os.path.join(TRUTH, f"{line}.array.tsv")):
        refs.append(("Array", [(c, int(s), int(e), kind) for c, s, e, kind, *_ in array_events(line) if c in ORDER]))
    mat = [row_state(e, len(regs), index) for _, e in refs] + [row_state(calls(lib, t), len(regs), index) for t, _ in TOOLS]
    panels.append(dict(lib=lib, regs=regs, title=title, panel=panel, mat=np.array(mat), labels=[n for n, _ in refs] + [n for _, n in TOOLS], refs=len(refs), chroms=list(index),
                       bounds=[index[ch][0] for ch in index] + [len(regs)]))

ROW, GAP, TOP, BOTTOM = 0.127, 0.47, 0.6, 0.5
heights = [p["mat"].shape[0] * ROW for p in panels]
total = sum(heights) + GAP * (len(panels) - 1) + TOP + BOTTOM
fig = plt.figure(figsize=(W, total), facecolor="white")
gs = fig.add_gridspec(len(panels), 1, height_ratios=heights, left=0.145, right=0.99, top=1 - TOP / total, bottom=BOTTOM / total, hspace=GAP * len(panels) / sum(heights))
cmap = ListedColormap(COLORS)
for k, p in enumerate(panels):
    ax = fig.add_subplot(gs[k])
    n_rows, n_cols = p["mat"].shape
    ax.imshow(p["mat"], cmap=cmap, vmin=-0.5, vmax=3.5, aspect="auto", interpolation="nearest", extent=(0, n_cols, n_rows, 0))
    for y in range(1, n_rows):
        ax.axhline(y, color="white", lw=0.4)
    for x in p["bounds"][1:-1]:
        ax.axvline(x, color=INK, lw=0.4)
    ax.add_patch(Rectangle((0, 0), n_cols, p["refs"], facecolor="none", edgecolor=INK, lw=1.1, zorder=3, clip_on=False))
    ax.set_yticks(np.arange(n_rows) + 0.5, p["labels"], fontsize=FS["small"], color=INK)
    for t in ax.get_yticklabels()[:p["refs"]]:
        t.set_fontweight("bold")
    ax.tick_params(axis="y", length=0, pad=2)
    ax.set_title(p["title"], loc="left", fontsize=FS["label"], fontweight="bold", color=INK, pad=3)
    mids = [(a + b) / 2 for a, b in zip(p["bounds"][:-1], p["bounds"][1:])]
    gap = n_cols * 0.0208
    mids = spread([min(m, n_cols - gap / 2) for m in mids], gap)
    ax.set_xticks(mids, [c.replace("chr", "") for c in p["chroms"]], fontsize=FS["tiny"], color=INK)
    ax.tick_params(axis="x", length=0, pad=1.5)
    if k == len(panels) - 1:
        ax.set_xlabel("Capture regions in genome order, by chromosome", fontsize=FS["label"], color=INK, labelpad=3)
    for s in ax.spines.values():
        s.set_color(INK)
        s.set_linewidth(0.5)
fig.legend(handles=[Patch(facecolor=COLORS[i], edgecolor="none", label=t) for i, t in LEGEND], loc="upper center", bbox_to_anchor=(0.555, 1 - 0.02 / total), ncol=3,
           frameon=False, fontsize=FS["small"], handlelength=1.2, columnspacing=1.2, labelcolor=INK)
fig.savefig(out("figure_events.png"), dpi=600)
fig.savefig(out("figure_events.pdf"))
with open(out("figure_events_values.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["library", "row", "chr", "region_start", "region_end", "state"])
    for p in panels:
        for label, states in zip(p["labels"], p["mat"]):
            for (ch, a, b), state in zip(p["regs"], states):
                if state:
                    w.writerow([p["lib"], label, ch, a, b, dict(LEGEND)[int(state)]])
