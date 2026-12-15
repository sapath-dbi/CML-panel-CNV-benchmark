import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from data import GAIN_COLOR, INK, LOSS_COLOR, MUTED, array_events, assessable_truth, capture_targets, clip_to_capture, from_array, out, scoring_truth, tsv

plt.rcParams["font.family"] = ["Arial", "DejaVu Sans"]
plt.rcParams["pdf.fonttype"] = 42
T = capture_targets("V1")
COL = {"gain": GAIN_COLOR, "loss": LOSS_COLOR}
EMPTY = "#d4d3ce"
FS = 9.5
W = 8.2
Y_ARRAY, Y_WGS, Y_TARGET, Y_TRUTH = 0.90, 0.71, 0.525, 0.365
BAR, TRUTH_BAR, TICK = 0.16, 0.09, 0.055
LINE, TOP, TITLE, BELOW, GAP, FOOT, RIGHT = 0.155, 0.03, 0.22, 0.2, 0.06, 0.6, 0.12
PAD = 4 / 72
SPACE = 0.045


def size(n):
    return "%.1f Mb" % (n / 1e6) if n >= 1e6 else "%.1f kb" % (n / 1e3)


def plural(n, word):
    return "%d %s%s" % (n, word, "" if n == 1 else "s")


def order(chrom):
    return int(chrom[3:]) if chrom[3:].isdigit() else {"X": 23, "Y": 24}[chrom[3:]]


def groups(lib, name):
    truth = [e for e in assessable_truth(lib) if not from_array(e)]
    arr = [r for r in array_events(name) if clip_to_capture(r[0], int(r[1]), int(r[2]), T)]
    link = []
    for r in arr:
        hit = clip_to_capture(r[0], int(r[1]), int(r[2]), T)
        link.append({i for i, e in enumerate(truth) if e[0] == r[0] and e[3] == r[3] and int(e[1]) <= hit[1] and int(e[2]) >= hit[0]})
    done, res = set(), []
    for i in range(len(arr)):
        if i in done:
            continue
        a, w = {i}, set(link[i])
        while True:
            more = {j for j in range(len(arr)) if link[j] & w} - a
            if not more:
                break
            a |= more
            for j in more:
                w |= link[j]
        done |= a
        res.append(([arr[j] for j in sorted(a)], [truth[j] for j in sorted(w)]))
    alone = [t for k, t in enumerate(truth) if not any(k in l for l in link)]
    raw = [r for r in tsv(scoring_truth(name)) if not from_array(r)]
    return sorted(res, key=lambda g: order(g[0][0][0])), alone, raw


def spread(centres, widths, hi, gap=0.06):
    p = list(centres)
    for i in range(len(p)):
        lo = widths[i] / 2 if i == 0 else p[i - 1] + (widths[i - 1] + widths[i]) / 2 + gap
        p[i] = max(p[i], lo)
    for i in reversed(range(len(p))):
        top = hi - widths[i] / 2 if i == len(p) - 1 else p[i + 1] - (widths[i + 1] + widths[i]) / 2 - gap
        p[i] = min(p[i], top)
    return p


panels, values = [], []
for lib, name, label in [("BV173_V1", "BV173", "BV173"), ("OM9_22_V1", "OM9_22", "OM9;22")]:
    res, alone, raw = groups(lib, name)
    for arr, truth in res:
        shown = len(arr) > 1 or len(truth) > 1
        letter = "ABCDEFGH"[len(panels)] if shown else ""
        if shown:
            panels.append((letter, label, arr, truth, raw))
        values.append([label, letter, arr[0][0], arr[0][3], len(arr), len(truth)])
    values += [[label, "", t[0], t[3], 0, 1] for t in alone]

handles = [Patch(fc=GAIN_COLOR, label="Gain"), Patch(fc=LOSS_COLOR, label="Loss"), Patch(fc=EMPTY, label="WGS event without capture targets"),
           Line2D([], [], color=INK, marker="|", linestyle="none", markersize=9, label="Capture target"),
           Patch(fc=INK, label="Truth event (WGS event trimmed to the capture targets)")]

probe = plt.figure(dpi=72)
renderer = probe.canvas.get_renderer()


def width(s, **kw):
    t = probe.text(0, 0, s, fontsize=FS, **kw)
    w = t.get_window_extent(renderer).width / 72
    t.remove()
    return w


plans = []
for letter, label, arr, truth, raw in panels:
    chrom, kind = arr[0][0], arr[0][3]
    lo, hi = min(int(r[1]) for r in arr), max(int(r[2]) for r in arr)
    pad = (hi - lo) * 0.02
    segs = [w for w in raw if w[0] == chrom and w[3] == kind and int(w[1]) <= hi and int(w[2]) >= lo]
    truth = sorted(truth, key=lambda t: int(t[1]))
    names = [", ".join(sorted({g for a, b, g in T[chrom] if a <= int(t[2]) and b >= int(t[1])})) for t in truth]
    lengths = ["(%s)" % size(int(t[2]) - int(t[1]) + 1) for t in truth]
    left = ["SNP array events (%d)" % len(arr), "WGS events (%d)" % len(segs), "Capture targets", "Truth events (%d)" % len(truth), "Position on chromosome %s (Mb)" % chrom[3:]]
    plans.append(dict(letter=letter, label=label, arr=arr, truth=truth, segs=segs, chrom=chrom, kind=kind, x0=(lo - pad) / 1e6, x1=(hi + pad) / 1e6,
                      names=names, lengths=lengths, left=left, mids=[(int(t[1]) + int(t[2])) / 2e6 for t in truth]))

L = max(width(s) for p in plans for s in p["left"]) + PAD + 0.06
AW = W - L - RIGHT
for p in plans:
    scale = AW / (p["x1"] - p["x0"])
    at = [(m - p["x0"]) * scale for m in p["mids"]]
    gene = [width(n, style="italic") for n in p["names"]]
    one = [g + SPACE + width(l) for g, l in zip(gene, p["lengths"])]
    spots = spread([a + (o - g) / 2 for a, o, g in zip(at, one, gene)], one, AW + RIGHT - 0.04, gap=0.12)
    if max(abs(a - (sp - (o - g) / 2)) for a, sp, o, g in zip(at, spots, one, gene)) > 0.8:
        two = [max(width(n, style="italic"), width(l)) for n, l in zip(p["names"], p["lengths"])]
        spots = spread(at, two, AW + RIGHT - 0.04, gap=0.1)
        p.update(lines=2, spots=spots, lead=0.16 if max(abs(a - b) for a, b in zip(at, spots)) > 0.3 else 0.07)
    else:
        p.update(lines=1, spots=spots, widths=one, genes=gene, lead=0.07)
    p["label_top"] = Y_TRUTH - TRUTH_BAR / 2 - p["lead"]
    p["y0"] = p["label_top"] - p["lines"] * LINE - 0.03
    p["y1"] = Y_ARRAY + BAR / 2 + 0.005

H = TOP + sum(TITLE + (p["y1"] - p["y0"]) + BELOW + GAP for p in plans) - GAP + FOOT
fig = plt.figure(figsize=(W, H), facecolor="white")
cur = H - TOP
for p in plans:
    ah = p["y1"] - p["y0"]
    top = cur - TITLE
    ax = fig.add_axes([L / W, (top - ah) / H, AW / W, ah / H])
    base = (cur - 0.17) / H
    fig.text(0.02 / W, base, p["letter"], fontsize=15, fontweight="bold", color=INK, va="baseline", ha="left")
    fig.text(L / W, base, "%s, chromosome %s %s: %s, %s" % (p["label"], p["chrom"][3:], p["kind"], plural(len(p["arr"]), "SNP array event"), plural(len(p["truth"]), "truth event")),
             fontsize=FS + 1.5, fontweight="bold", color=INK, va="baseline", ha="left")
    chrom, kind, x0, x1 = p["chrom"], p["kind"], p["x0"], p["x1"]
    lo, hi = min(int(r[1]) for r in p["arr"]), max(int(r[2]) for r in p["arr"])
    for r in p["arr"]:
        s, e = int(r[1]), int(r[2])
        ax.barh(Y_ARRAY, (e - s) / 1e6, left=s / 1e6, height=BAR, color=COL[kind], edgecolor="white", linewidth=1.4)
        ax.text((s + e) / 2e6, Y_ARRAY, size(e - s + 1), ha="center", va="center", color="white", fontsize=FS, fontweight="bold")
    hits = 0
    for w in p["segs"]:
        s, e = int(w[1]), int(w[2])
        has = any(t[0] == w[0] and int(t[1]) >= s and int(t[2]) <= e for t in p["truth"])
        assert has == any(a <= e and b >= s for a, b, _ in T.get(chrom, []))
        hits += has
        ax.barh(Y_WGS, (e - s) / 1e6, left=s / 1e6, height=BAR, color=COL[kind] if has else EMPTY, edgecolor="white", linewidth=1.0)
    assert hits == len(p["truth"])
    for a, b, _ in T.get(chrom, []):
        if b >= x0 * 1e6 and a <= x1 * 1e6:
            ax.plot([(a + b) / 2e6] * 2, [Y_TARGET - TICK, Y_TARGET + TICK], color=INK, linewidth=0.5)
    per = (x1 - x0) / AW
    for k, (t, n, l, m, sp) in enumerate(zip(p["truth"], p["names"], p["lengths"], p["mids"], p["spots"])):
        s, e = int(t[1]), int(t[2])
        ax.barh(Y_TRUTH, max((e - s) / 1e6, (x1 - x0) * 0.004), left=s / 1e6, height=TRUTH_BAR, color=INK)
        x = x0 + sp * per
        if p["lines"] == 1:
            start = x - p["widths"][k] / 2 * per
            x = start + p["genes"][k] / 2 * per
        ax.plot([m, x], [Y_TRUTH - TRUTH_BAR / 2 - 0.015, p["label_top"] + 0.02], color=MUTED, linewidth=0.6, clip_on=False)
        if p["lines"] == 1:
            ax.text(start, p["label_top"], n, ha="left", va="top", fontsize=FS, fontstyle="italic", color=INK, clip_on=False)
            ax.text(start + (width(n, style="italic") + SPACE) * per, p["label_top"], l, ha="left", va="top", fontsize=FS, color=INK, clip_on=False)
        else:
            ax.text(x, p["label_top"], n, ha="center", va="top", fontsize=FS, fontstyle="italic", color=INK, clip_on=False)
            ax.text(x, p["label_top"] - LINE, l, ha="center", va="top", fontsize=FS, color=INK, clip_on=False)
    ax.set_xlim(x0, x1)
    ax.set_ylim(p["y0"], p["y1"])
    ax.set_yticks([Y_ARRAY, Y_WGS, Y_TARGET, Y_TRUTH])
    ax.set_yticklabels(p["left"][:4], fontsize=FS, color=INK)
    if hi - lo < 1e6:
        ax.xaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%.2f"))
    ax.tick_params(axis="x", labelsize=FS, colors=INK, length=3, pad=2)
    ax.tick_params(axis="y", length=0, pad=PAD * 72)
    fig.canvas.draw()
    edge = min([t.get_window_extent().x0 / fig.dpi for t, v in zip(ax.get_xticklabels(), ax.get_xticks()) if x0 <= v <= x1 and t.get_text()] + [L - PAD])
    fig.text((min(L - PAD, edge - 0.1)) / W, (top - ah - 5 / 72) / H, p["left"][4], fontsize=FS, color=INK, ha="right", va="top")
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    print(p["letter"], p["label"], chrom, kind, "array", len(p["arr"]), "truth", len(p["truth"]), "WGS events", len(p["segs"]), "with targets", hits, "label lines", p["lines"])
    cur = top - ah - BELOW - GAP
plt.close(probe)
fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.005), ncol=3, frameon=False, fontsize=FS, handlelength=1.4, columnspacing=1.6)
print("figure %.2f x %.2f in, height/width %.3f" % (W, H, H / W))
stem = os.path.splitext(out("figure_array_truth_match.png"))[0]
fig.savefig(stem + ".png", dpi=400)
fig.savefig(stem + ".pdf")

with open(out("figure_array_truth_match_values.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["Cell line", "Panel", "Chromosome", "Type", "SNP array events", "Truth events"])
    w.writerows(values)
