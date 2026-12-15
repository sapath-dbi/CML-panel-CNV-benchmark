import csv
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

import venn
from data import EVENT_COLORS, INK, PANELS, TRUTH, array_events, bench, capture_targets, clip_to_capture, coverage, out, tsv
from textsize import sizes

PANEL = "V1"
LINES = (("OM9;22", "OM9_22", "OM9_22_V1"), ("BV173", "BV173", "BV173_V1"))
MIN_COVERAGE = 0.5
LOCUS_GAP = 2_000_000
ROWS = (("Array", 4.0), ("WGS", 3.0))
GENE_Y, TARGET_Y = 1.75, 0.7
GENE_COLOR, OTHER_COLOR, TARGET_COLOR = "#5f5e5a", "#c4c3bd", "#9b9a94"
CDS_HALF, UTR_HALF = 0.2, 0.1
AXES_H, GAP_H, TOP_H, BOTTOM_H, LEGEND_H = 2.05, 1.3, 1.05, 0.8, 0.6
FS = sizes(venn.WIDTH)
plt.rcParams["font.family"] = ["Arial", "DejaVu Sans"]
plt.rcParams["pdf.fonttype"] = 42


def copies(kind, cn):
    n = [int(x) for x in str(cn).split("~")]
    return min(n) if kind == "loss" else max(n)


def color(kind, cn):
    return EVENT_COLORS[("loss", min(cn, 1))] if kind == "loss" else EVENT_COLORS[("gain", 3 if cn <= 3 else 4)]


def chrom_order(c):
    return int(c[3:]) if c[3:].isdigit() else 23


def bed_genes(name):
    return [(c, int(s) + 1, int(e), g) for c, s, e, g, *_ in tsv(PANELS, "annotation", name)]


def gene_models():
    found = {}
    with open(os.path.join(PANELS, "annotation", "gene_models.tsv"), encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="	"):
            m = found.setdefault(r["gene"], dict(chr=r["chr"], strand=r["strand"], transcript=r["transcript"], refseq=r["refseq_match"], set=r["transcript_set"],
                                                 cds=(int(r["cds_start"]), int(r["cds_end"])) if r["cds_start"] else None, exons=[]))
            m["exons"].append((int(r["exon_start"]), int(r["exon_end"])))
    for m in found.values():
        m["start"], m["end"] = min(s for s, _ in m["exons"]), max(e for _, e in m["exons"])
    return found


def draw_gene(ax, name, m, x0, x1, renderer, of_interest):
    span = x1 - x0
    shade = GENE_COLOR if of_interest else OTHER_COLOR
    a, b = max(m["start"], x0), min(m["end"], x1)
    ax.plot([a, b], [GENE_Y, GENE_Y], color=shade, lw=1.2, solid_capstyle="butt", zorder=2)
    width = span / 700
    for s, e in m["exons"]:
        ax.add_patch(plt.Rectangle((s, GENE_Y - UTR_HALF), max(e - s + 1, width), 2 * UTR_HALF, fc=shade, ec="none", zorder=3))
        if m["cds"] and s <= m["cds"][1] and e >= m["cds"][0]:
            cs, ce = max(s, m["cds"][0]), min(e, m["cds"][1])
            ax.add_patch(plt.Rectangle((cs, GENE_Y - CDS_HALF), max(ce - cs + 1, width), 2 * CDS_HALF, fc=shade, ec="none", zorder=3))
    w, h, sign = span * 0.006, 0.13, 1 if m["strand"] == "+" else -1
    p = a + span / 32
    while p < b - span / 64:
        if all(p + 2 * w < s or p - 2 * w > e for s, e in m["exons"]):
            ax.plot([p - sign * w, p, p - sign * w], [GENE_Y + h, GENE_Y, GENE_Y - h], color=shade, lw=1.4, solid_capstyle="butt", zorder=2)
        p += span / 16
    ax.text((a + b) / 2, GENE_Y + CDS_HALF + 0.1, name, ha="center", va="bottom", fontsize=FS["label"], fontstyle="italic", color=INK)
    if of_interest:
        exon_numbers(ax, m, x0, x1, renderer)


def exon_numbers(ax, m, x0, x1, renderer):
    last = len(m["exons"])
    shown = [(n, (s + e) / 2) for n, (s, e) in enumerate(m["exons"], start=1) if e >= x0 and s <= x1]
    for step in (1, 2, 5, 10):
        wanted = sorted((v for v in shown if v[0] in (1, last) or v[0] % step == 0), key=lambda v: (v[0] not in (1, last), v[0]))
        placed, boxes, numbers, crowded = [], [], [], False
        for n, x in wanted:
            t = ax.text(x, GENE_Y - CDS_HALF - 0.08, str(n), ha="center", va="top", fontsize=FS["small"], color=INK)
            box = t.get_window_extent(renderer).expanded(1.3, 1.0)
            hits = [k for k, o in enumerate(boxes) if box.overlaps(o)]
            if hits:
                t.remove()
                crowded = crowded or any(numbers[k] not in (1, last) for k in hits)
            else:
                placed.append(t)
                boxes.append(box)
                numbers.append(n)
        if not crowded or step == 10:
            return
        for t in placed:
            t.remove()


def arrowhead(ax, edge, y, inward):
    ax.add_patch(plt.Polygon([(edge, y), (edge + inward, y + 0.25), (edge + inward, y - 0.25)], closed=True, fc=INK, ec="none", zorder=4))


targets = capture_targets(PANEL)
goi = bed_genes("GOI_genes.bed")
goi_names = {g for *_, g in goi}
models = gene_models()
genes = sorted({g for *_, g in bed_genes(PANEL + "_genes.bed")} | goi_names, key=lambda g: (chrom_order(models[g]["chr"]), models[g]["start"]))
goi_targets = {}
for c, gs, ge, g in goi:
    for s, e, _ in targets.get(c, []):
        if s <= ge and e >= gs:
            goi_targets.setdefault(c, []).append((s, e, g))


def goi_hit(c, s, e):
    return sorted({g for ts, te, g in goi_targets.get(c, []) if ts <= e and te >= s})


panels, used = [], set()
for title, name, lib in LINES:
    reported = {"Array": [dict(chr=r[0], start=int(r[1]), end=int(r[2]), type=r[3], cn=copies(r[3], r[4]), cn_text=r[4], fraction=float(r[8])) for r in array_events(name)],
                "WGS": [dict(chr=r[0], start=int(r[1]), end=int(r[2]), type=r[3], cn=int(r[4]), cn_text=r[4]) for r in tsv(TRUTH, name + ".truth.tsv")]}
    same_type = {src: {} for src in reported}
    for src, events in reported.items():
        for ev in events:
            same_type[src].setdefault((ev["chr"], ev["type"]), []).append((ev["start"], ev["end"]))
    clipped = {"Array": [], "WGS": []}
    for ev in reported["Array"]:
        hit = clip_to_capture(ev["chr"], ev["start"], ev["end"], targets)
        if hit:
            cov = coverage(same_type["WGS"].get((ev["chr"], ev["type"]), []), ev["start"], ev["end"])
            clipped["Array"].append(dict(ev, clip_start=hit[0], clip_end=hit[1], coverage=cov, supported=cov >= MIN_COVERAGE))
    for c, s, e, kind, raw_s, raw_e, cn, source, *_ in tsv(bench(lib, "cnvkit"), "jaccard", "gt_bedified", "bedified.origin.tsv"):
        if source.endswith("_array"):
            continue
        cov = coverage(same_type["Array"].get((c, kind), []), int(s), int(e))
        clipped["WGS"].append(dict(chr=c, start=int(raw_s), end=int(raw_e), type=kind, cn=int(cn), cn_text=cn, clip_start=int(s), clip_end=int(e), coverage=cov, supported=cov >= MIN_COVERAGE))
    for src in clipped:
        for ev in clipped[src]:
            ev["goi"] = goi_hit(ev["chr"], ev["clip_start"], ev["clip_end"])
            if ev["goi"]:
                used.add((ev["type"], min(ev["cn"], 1) if ev["type"] == "loss" else (3 if ev["cn"] <= 3 else 4)))
    hit_genes = {g for src in clipped for ev in clipped[src] for g in ev["goi"]}
    loci = []
    for c, gs, ge, g in sorted((x for x in goi if x[3] in hit_genes), key=lambda x: (chrom_order(x[0]), x[1])):
        if loci and loci[-1]["chr"] == c and gs - loci[-1]["end"] < LOCUS_GAP:
            loci[-1]["end"] = max(loci[-1]["end"], ge)
            loci[-1]["genes"].append(g)
        else:
            loci.append(dict(chr=c, start=gs, end=ge, genes=[g]))
    panels.append((title, reported, clipped, loci))

ncols = 2
nrows = [-(-len(loci) // ncols) for _, _, _, loci in panels]
heights = [TOP_H + n * AXES_H + (n - 1) * GAP_H + BOTTOM_H for n in nrows] + [LEGEND_H]
fig = plt.figure(figsize=(venn.WIDTH, sum(heights) + venn.HEIGHT), facecolor="white")
strip, loci_part = fig.subfigures(2, 1, height_ratios=[venn.HEIGHT, sum(heights)], hspace=0)
subfigs = loci_part.subfigures(len(heights), 1, height_ratios=heights, hspace=0)
values, drawn = [], []
renderer = fig.canvas.get_renderer()
strip.set_facecolor("white")
strip.text(0.004, 0.99, "A", fontsize=FS["letter"], fontweight="bold", color=INK, va="top", ha="left")
subfigs[0].text(0.004, 0.998, "B", fontsize=FS["letter"], fontweight="bold", color=INK, va="top", ha="left")
for sub, (title, reported, clipped, loci), n, h in zip(subfigs, panels, nrows, heights):
    sub.set_facecolor("white")
    sub.text(0.035, 0.995, title, fontsize=FS["title"], fontweight="bold", color=INK, va="top", ha="left")
    axes = sub.subplots(n, ncols, squeeze=False)
    sub.subplots_adjust(left=0.09, right=0.985, top=1 - TOP_H / h, bottom=BOTTOM_H / h, hspace=GAP_H / AXES_H, wspace=0.22)
    for ax in axes.ravel()[len(loci):]:
        ax.set_visible(False)
    for ax, locus in zip(axes.ravel(), loci):
        c, s, e = locus["chr"], locus["start"], locus["end"]
        pad = max((e - s) * 0.2, 2000)
        x0, x1 = s - pad, e + pad
        span = x1 - x0
        ax.set_xlim(x0, x1)
        ax.set_ylim(0.35, 4.45)
        for ts, te, _ in targets[c]:
            if ts <= x1 and te >= x0:
                ax.add_patch(plt.Rectangle((ts, TARGET_Y - 0.14), max(te - ts, span / 700), 0.28, fc=TARGET_COLOR, ec="none"))
        for g in genes:
            m = models[g]
            if m["chr"] == c and m["start"] <= x1 and m["end"] >= x0:
                draw_gene(ax, g, m, x0, x1, renderer, g in goi_names)
                drawn.append(g)
        for src, y in ROWS:
            for ev in reported[src]:
                if ev["chr"] == c and ev["start"] <= x1 and ev["end"] >= x0:
                    a, b = max(ev["start"], x0), min(ev["end"], x1)
                    ax.add_patch(plt.Rectangle((a, y - 0.07), b - a, 0.14, fc=color(ev["type"], ev["cn"]), ec="none", alpha=0.75))
                    if ev["start"] < x0:
                        arrowhead(ax, x0, y, span * 0.02)
                    if ev["end"] > x1:
                        arrowhead(ax, x1, y, -span * 0.02)
            for ev in clipped[src]:
                if ev["chr"] == c and ev["clip_start"] <= x1 and ev["clip_end"] >= x0:
                    a, b = max(ev["clip_start"], x0), min(ev["clip_end"], x1)
                    ax.add_patch(plt.Rectangle((a, y - 0.3), max(b - a, span / 500), 0.6, fc=color(ev["type"], ev["cn"]), ec=INK, lw=0.7))
                    if not ev["supported"]:
                        label = dict(fontsize=FS["small"], fontstyle="italic", fontweight="bold", color=INK, va="center", bbox=dict(fc="white", ec="none", pad=1.5), zorder=5)
                        if x1 - b >= 0.19 * span:
                            ax.text(b + span * 0.012, y, f"{src} only", ha="left", **label)
                        elif a - x0 >= 0.19 * span:
                            ax.text(a - span * 0.012, y, f"{src} only", ha="right", **label)
                        else:
                            ax.text((a + b) / 2, y, f"{src} only", ha="center", **label)
                    values.append([title, c, ", ".join(locus["genes"]), src, ev["type"], ev["cn_text"], ev["start"], ev["end"], ev["clip_start"], ev["clip_end"],
                                   f'{ev["fraction"]:.1f}' if "fraction" in ev else "", f'{ev["coverage"]:.3f}', "yes" if ev["supported"] else "no", ", ".join(ev["goi"])])
        ax.set_yticks([4.0, 3.0, GENE_Y, TARGET_Y])
        ax.set_yticklabels(["Array", "WGS", "Genes", "Targets"], fontsize=FS["label"], color=INK)
        ticks = [x0 + span * f for f in (0.05, 0.35, 0.65, 0.95)]
        ax.set_xticks(ticks)
        ax.set_xticklabels([f"{t / 1e6:.3f}" if span < 3e6 else f"{t / 1e6:.1f}" for t in ticks], fontsize=FS["small"], color=INK)
        window = f"{span / 1e3:,.0f} kb" if span < 3e6 else f"{span / 1e6:.1f} Mb"
        ax.set_xlabel(f"Position on {c} (Mb); window {window}", fontsize=FS["small"], color=INK, labelpad=3)
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
        ax.spines["bottom"].set_color("#b9b8b2")
        ax.tick_params(length=0)
        ax.tick_params(axis="y", pad=8)
        head = ax.text(0, 1.04, c, transform=ax.transAxes, fontsize=FS["axis"], fontweight="bold", color=INK, va="bottom")
        ax.annotate(", ".join(locus["genes"]), xy=(1, 0), xycoords=head, xytext=(7, 0), textcoords="offset points", fontsize=FS["axis"], fontweight="bold", fontstyle="italic", color=INK, va="bottom")

names = {("loss", 0): "Loss, CN 0", ("loss", 1): "Loss, CN 1", ("gain", 3): "Gain, CN 3", ("gain", 4): "Gain, CN ≥4"}
handles = [Patch(fc=EVENT_COLORS[k], label=names[k]) for k in names if k in used]
handles += [Patch(fc="white", ec=INK, label="Thick bar: event trimmed to the capture targets"), Patch(fc="#cfcfcf", ec="none", label="Thin bar: event as reported")]
subfigs[-1].legend(handles=handles, loc="center", ncol=len(handles), frameon=False, fontsize=FS["small"], columnspacing=1.1, handlelength=1.5, handletextpad=0.5)
found = venn.counts()
assert [c["name"] for c in found] == [title for title, *_ in panels]
venn.strip(strip, found)
fig.savefig(out("figure_array_wgs_loci.png"), dpi=600)
fig.savefig(out("figure_array_wgs_loci.pdf"))
with open(out("figure_array_wgs_loci_values.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["cell_line", "chr", "locus_genes", "platform", "type", "cn", "reported_start", "reported_end", "clipped_start", "clipped_end", "aberrant_cell_fraction_pct",
                "coverage_by_other_platform", "supported", "genes_of_interest_with_overlapped_targets"])
    w.writerows(values)
for title, _, clipped, loci in panels:
    print(title, "loci:", "; ".join(f'{l["chr"]} {", ".join(l["genes"])}' for l in loci))
for g in dict.fromkeys(drawn):
    print("gene model:", g, models[g]["transcript"], models[g]["refseq"], models[g]["set"], "gene of interest" if g in goi_names else "other gene")
