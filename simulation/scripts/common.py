import bisect
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
INPUTS = os.path.join(ROOT, "inputs")
DESIGN = os.path.join(ROOT, "design")
RESULTS = os.path.join(ROOT, "results")
FIGURES = os.path.join(ROOT, "figures")

DEL_CHROM = "chr7"
DEL_START_1 = 50344826
DEL_END_1 = 50395530
DEL_START = DEL_START_1 - 1
DEL_END = DEL_END_1
TRANSCRIPT = "NM_006060.6"
GENE = "IKZF1"

CHROMS = ["chr%d" % i for i in range(1, 23)] + ["chrX", "chrY"]
CHROM_RANK = {c: i for i, c in enumerate(CHROMS)}

BACKBONES = [("25kb", "Targets_Twist_25kb_CNV_Backbone_hg38.bed"),
             ("50kb", "Targets_Twist_50kb_CNV_Backbone_hg38.bed"),
             ("100kb", "Targets_Twist_100kb_CNV_backbone_hg38.bed")]
PANELS = ["V1", "V2"]
SJ_XLSX = os.path.join(INPUTS, "sjpedpanel", "ccr-24-1063_supplementary_tables_1_suppts1.xlsx")
CHAIN = os.path.join(INPUTS, "chain", "hg19ToHg38.over.chain.gz")

STD_HEADER = ["chrom", "start", "end", "name", "component", "label"]


def sort_key(row):
    return (CHROM_RANK.get(row[0], 99), row[0], row[1], row[2])


def read_std_bed(path):
    rows = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            rows.append((f[0], int(f[1]), int(f[2]), f[3], f[4], f[5]))
    return rows


def write_std_bed(path, rows):
    rows = sorted(rows, key=sort_key)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("#" + "\t".join(STD_HEADER) + "\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    return rows


def read_exons(gene=GENE, transcript=TRANSCRIPT):
    ex = {}
    with open(os.path.join(INPUTS, "custom", "V1_exons.bed"), encoding="utf-8") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[3] == gene and f[5] == transcript:
                ex[int(f[6])] = (f[0], int(f[1]), int(f[2]))
    return ex


def union_bases(intervals):
    total, cur_s, cur_e = 0, None, None
    for s, e in sorted(intervals):
        if cur_e is None or s > cur_e:
            if cur_e is not None:
                total += cur_e - cur_s
            cur_s, cur_e = s, e
        elif e > cur_e:
            cur_e = e
    if cur_e is not None:
        total += cur_e - cur_s
    return total


def clip(intervals, lo, hi):
    return [(max(s, lo), min(e, hi)) for s, e in intervals if s < hi and e > lo]


def quartiles(values):
    v = sorted(values)
    n = len(v)
    if n == 0:
        return None, None, None

    def q(p):
        h = (n - 1) * p
        lo = int(h)
        hi = min(lo + 1, n - 1)
        return v[lo] + (v[hi] - v[lo]) * (h - lo)
    return q(0.25), q(0.5), q(0.75)


def spacings(positions_by_chrom):
    out = []
    for chrom, pos in positions_by_chrom.items():
        p = sorted(set(pos))
        out.extend(b - a for a, b in zip(p, p[1:]))
    return out


def fmt(x, nd=0):
    if x is None:
        return "NA"
    if nd == 0:
        return str(int(round(x)))
    return ("%." + str(nd) + "f") % x
