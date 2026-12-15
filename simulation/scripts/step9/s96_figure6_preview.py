import collections
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results" / "step9_cn123"
GENE_TSV = ROOT.parent / "truth" / "panels" / "annotation" / "gene_models.tsv"
OUT = ROOT / "figures" / "preview_20261201"
plt.rcParams["font.family"] = ["Arial", "DejaVu Sans"]
plt.rcParams["pdf.fonttype"] = 42

LOCI = [("cdkn2a", "CDKN2A/B", "chr9", 21_861_593, 22_007_658, 21_700_000, 22_140_000),
        ("ikzf1", "IKZF1", "chr7", 50_275_254, 50_395_530, 50_200_000, 50_500_000)]
STATES = [("cn1", "Simulated loss\n(copy number 1)", "loss", 1.0), ("cn3", "Simulated gain\n(copy number 3)", "gain", 1.0),
          ("cn2", "No event\n(copy number 2)", None, 0.6)]
DESIGNS = [("V1", "Panel alone"), ("V1_Twist100kb", "Panel\n+ backbone 100 kb"),
           ("V1_Twist50kb", "Panel\n+ backbone 50 kb"), ("V1_Twist25kb", "Panel\n+ backbone 25 kb")]
SEEDS = 10
INK, MUTED, RULE = "#0b0b0b", "#52514e", "#dcdbd5"
LOSS, GAIN = "#a79fe0", "#e6a98c"
TARGET = "#3a3a37"
BACKBONE, BACKBONE_EDGE, BB_W = "#4a9ee0", "#0b3c78", 0.006
FS_LABEL, FS_SMALL, FS_TICK = 7, 6.2, 6.2

GENE_Y = -1.0
H_EVENT, H_TARGET, H_GAP, H_SECTION = 0.9, 0.9, 1.6, 3.2
FIGSIZE = (6.5, 6.85)


def bed(design, chrom):
    return [(int(f[1]) + 1, int(f[2])) for f in (l.split("\t") for l in open(ROOT / "design" / "step4" / f"{design}.bed"))
            if f[0] == chrom]


PANEL = {c: bed("V1", c) for _, _, c, *_ in LOCI}
segs = collections.defaultdict(list)
for r in csv.DictReader(open(RES / "cnvkit_nocen_segments_window.tsv"), delimiter="\t"):
    segs[(r["locus"], r["state"], r["design"], int(r["seed"]))].append((int(r["start"]) + 1, int(r["end"]), int(r["cn"])))
assert len(segs) == 240, len(segs)
jac = {(r["locus"], r["state"], r["design"], int(r["seed"])): r for r in
       csv.DictReader(open(RES / "cnvkit_nocen_jaccard.tsv"), delimiter="\t")}
assert len(jac) == 240, len(jac)
for locus, _, chrom, e0, e1, x0, x1 in LOCI:
    for d, _ in DESIGNS:
        for s in range(1, SEEDS + 1):
            assert not [x for x in segs[(locus, "cn2", d, s)] if x[2] != 2 and x[1] > x0 and x[0] < x1], (locus, d, s)
            assert jac[(locus, "cn2", d, s)]["n_right_type"] == "0" if "n_right_type" in jac[(locus, "cn2", d, s)] else True

GENES = {}
for r in csv.DictReader(open(GENE_TSV, encoding="utf-8"), delimiter="\t"):
    m = GENES.setdefault(r["gene"], dict(chr=r["chr"], exons=[], set=r["transcript_set"],
                                         cds=(int(r["cds_start"]), int(r["cds_end"])) if r["cds_start"] else None))
    m["exons"].append((int(r["exon_start"]), int(r["exon_end"])))
for m in GENES.values():
    m["start"], m["end"] = min(s for s, _ in m["exons"]), max(e for _, e in m["exons"])


def draw_genes(ax, chrom, x0, x1):
    span = x1 - x0
    here = sorted((m["start"], n) for n, m in GENES.items() if m["chr"] == chrom and m["end"] >= x0 and m["start"] <= x1)
    for k, (_, name) in enumerate(here):
        m = GENES[name]
        assert m["set"] == "MANE_Select", (name, m["set"])
        a, b = max(m["start"], x0), min(m["end"], x1)
        ax.plot([a, b], [GENE_Y, GENE_Y], color=INK, lw=0.5, solid_capstyle="butt", zorder=2)
        w = span / 700
        for s, e in m["exons"]:
            ax.add_patch(Rectangle((s, GENE_Y - 0.25), max(e - s + 1, w), 0.5, fc=INK, ec="none", zorder=3))
            if m["cds"] and s <= m["cds"][1] and e >= m["cds"][0]:
                cs, ce = max(s, m["cds"][0]), min(e, m["cds"][1])
                ax.add_patch(Rectangle((cs, GENE_Y - 0.45), max(ce - cs + 1, w), 0.9, fc=INK, ec="none", zorder=3))
        right = len(here) > 1 and k == len(here) - 1
        ax.text(b + span * 0.01 if right else a - span * 0.01, GENE_Y, name, va="center", ha="left" if right else "right",
                fontsize=FS_SMALL, fontstyle="italic", color=INK)


layout, y = [], -2.4
for state, slabel, kind, rh in STATES:
    ev_top = y
    y -= (H_EVENT + 0.5) if kind else 0.3
    blocks = []
    for design, dlabel in DESIGNS:
        t_top = y
        rep_top = t_top - H_TARGET - 0.2
        blocks.append((design, dlabel, t_top, rep_top))
        y = rep_top - SEEDS * rh - H_GAP
    layout.append((state, slabel, kind, rh, ev_top, blocks, y + H_GAP))
    y -= H_SECTION
y_bottom = layout[-1][6]

fig = plt.figure(figsize=FIGSIZE, facecolor="white")
L, B, T, CW, GAPX = 0.215, 0.085, 0.945, 0.29, 0.105
axes = [fig.add_axes([L, B, CW, T - B]), fig.add_axes([L + CW + GAPX, B, CW, T - B])]
for j, ((locus, llabel, chrom, e0, e1, x0, x1), ax) in enumerate(zip(LOCI, axes)):
    span = x1 - x0
    draw_genes(ax, chrom, x0, x1)
    for state, slabel, kind, rh, ev_top, blocks, sec_bottom in layout:
        col = LOSS if kind == "loss" else GAIN
        if kind:
            ax.add_patch(Rectangle((e0, ev_top - H_EVENT), e1 - e0 + 1, H_EVENT, fc=col, ec="none"))
            ax.plot([x0, x1], [ev_top - H_EVENT, ev_top - H_EVENT], color=RULE, lw=0.4)
        if j == 0 and kind:
            ax.text(x0 - span * 0.03, ev_top - H_EVENT / 2, "Simulated event", va="center", ha="right", fontsize=FS_SMALL, color=MUTED)
        for design, dlabel, t_top, rep_top in blocks:
            for a, b in bed(design, chrom):
                if b > x0 and a < x1:
                    if any(s <= b and e >= a for s, e in PANEL[chrom]):
                        ax.add_patch(Rectangle((a, t_top - H_TARGET), max(b - a, span * 0.0012), H_TARGET, fc=TARGET, ec="none"))
                    else:
                        w = span * BB_W
                        ax.add_patch(Rectangle(((a + b) / 2 - w / 2, t_top - H_TARGET), w, H_TARGET, fc=BACKBONE,
                                               ec=BACKBONE_EDGE, lw=0.4, zorder=4))
            for k in range(SEEDS + 1):
                ax.plot([x0, x1], [rep_top - k * rh, rep_top - k * rh], color=RULE, lw=0.3 if 0 < k < SEEDS else 0.5, zorder=1)
            n = 0
            for seed in range(1, SEEDS + 1):
                yy = rep_top - seed * rh
                hit = False
                for a, b, cn in segs[(locus, state, design, seed)]:
                    if cn == 2 or b < x0 or a > x1:
                        continue
                    assert cn in (1, 3), cn
                    c = LOSS if cn < 2 else GAIN
                    a2, b2 = max(a, x0), min(b, x1)
                    ax.add_patch(Rectangle((a2, yy + 0.08 * rh), b2 - a2 + 1, 0.84 * rh, fc=c, ec="none", zorder=2))
                    if b > x1:
                        ax.plot(x1 + span * 0.012, yy + 0.5 * rh, marker=">", color=c, ms=2.6, mew=0, clip_on=False)
                    if a < x0:
                        ax.plot(x0 - span * 0.012, yy + 0.5 * rh, marker="<", color=c, ms=2.6, mew=0, clip_on=False)
                    if b >= e0 and a <= e1 and (kind is None or (cn < 2) == (kind == "loss")):
                        hit = True
                n += hit
            assert n == sum(jac[(locus, state, design, s)]["n_right_type"] != "0" for s in range(1, SEEDS + 1))
            ok = sum(jac[(locus, state, design, s)]["detected"] == "yes" for s in range(1, SEEDS + 1)) if kind else n
            mid = rep_top - SEEDS * rh / 2
            ax.text(x1 + span * 0.15, mid, f"{ok}" + (f" ({n})" if ok != n else ""), va="center", ha="center",
                    fontsize=FS_LABEL, color=INK if ok else MUTED)
            if j == 0:
                ax.text(x0 - span * 0.03, mid, dlabel, va="center", ha="right", fontsize=FS_LABEL, color=INK, linespacing=1.1)
        if j == 0:
            top = ev_top
            ax.plot([x0 - span * 0.60] * 2, [top, sec_bottom], color=MUTED, lw=0.6, clip_on=False)
            ax.text(x0 - span * 0.66, (top + sec_bottom) / 2, slabel, rotation=90, va="center", ha="center",
                    fontsize=FS_LABEL + 0.5, color=INK, linespacing=1.1)
    ax.text(x1 + span * 0.15, layout[0][4] + 0.3, "Detected\n/ 10", va="bottom", ha="center", fontsize=FS_SMALL, color=MUTED,
            linespacing=1.05)
    if j == 0:
        ax.text(x0 - span * 0.03, GENE_Y, "Genes", va="center", ha="right", fontsize=FS_SMALL, color=MUTED)
    for x in (e0, e1):
        ax.plot([x, x], [y_bottom, GENE_Y - 0.6], color=INK, lw=0.4, zorder=4)
    ax.set_xlim(x0, x1)
    ax.set_ylim(y_bottom - 0.3, 0.2)
    ax.set_yticks([])
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_linewidth(0.5)
    ax.spines["bottom"].set_color(MUTED)
    ticks = list(range(x0, x1 + 1, 100_000))
    ax.set_xticks(ticks, [f"{t / 1e6:.1f}" for t in ticks], fontsize=FS_TICK, color=MUTED)
    ax.tick_params(axis="x", length=2, width=0.5, color=MUTED, pad=1.5)
    ax.set_xlabel(f"Chromosome {chrom[3:]} position (Mb, GRCh38)", fontsize=FS_LABEL, color=INK, labelpad=2)
    bb = ax.get_position()
    fig.text(0.01 if j == 0 else bb.x0 - 0.035, T + 0.02, "AB"[j], fontsize=10, fontweight="bold", color=INK, va="bottom")
    fig.text(bb.x0, T + 0.02, llabel, fontsize=8.5, fontweight="bold", fontstyle="italic", color=INK, va="bottom")

fig.legend(handles=[
    Patch(fc=LOSS, ec="none", label="Called loss, copy number 1"),
    Patch(fc=GAIN, ec="none", label="Called gain, copy number 3"),
    Patch(fc=TARGET, ec="none", label="Panel target"),
    Patch(fc=BACKBONE, ec=BACKBONE_EDGE, lw=0.4, label="Backbone probe (added)"),
    Line2D([], [], color=INK, lw=0.6, label="Simulated event boundaries")],
    loc="lower center", bbox_to_anchor=(0.5, 0.0), ncol=5, frameon=False, fontsize=FS_SMALL,
    handlelength=1.3, handleheight=0.7, columnspacing=1.3, handletextpad=0.5)
OUT.mkdir(parents=True, exist_ok=True)
fig.savefig(OUT / "Figure6_backbone_simulation_preview.png", dpi=600)
fig.savefig(OUT / "Figure6_backbone_simulation_preview.pdf")
plt.close(fig)
print("written", OUT)
