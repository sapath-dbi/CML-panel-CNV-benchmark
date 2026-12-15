#!/usr/bin/env python3
import csv
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
DRAGEN = os.environ["CML_DRAGEN_VCF"]
FILES = dict(l.rstrip("\n").split("\t") for l in open(os.environ["CML_WGS_NAMES"], encoding="utf-8") if l.strip())
SEG = os.environ["CML_PANEL_SEG"].split(os.pathsep)[:2]
MIN_LEN = 100_000
LINES = {"AR230_WGS": "AR230", "AR230_WGS2": "AR230", "LAMA84_WGS": "LAMA84", "LAMA84_WGS2": "LAMA84",
         "KCL22_WGS2": "KCL22", "KCL22_WGS": "KCL22", "K562_WGS2": "K562", "K562_WGS": "K562",
         "BV173_WGS": "BV173", "BV173_WGS2": "BV173", "MYL_WGS": "MYL", "MYL_WGS2": "MYL",
         "OM9_22_WGS": "OM9_22", "OM9_22_WGS2": "OM9_22"}
BCR_ABL = {"BCR": ("chr22", 23180509, 23318037), "ABL1": ("chr9", 130713016, 130887675)}


def ov(a, b, c, d):
    return max(0, min(b, d) - max(a, c) + 1)


def read_cnv(name):
    out = []
    with open(os.path.join(DRAGEN, FILES[name] + ".cnv.vcf"), encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            m = re.search(r":(\d+)-(\d+)$", c[2])
            f = dict(zip(c[8].split(":"), c[9].split(":")))
            out.append(dict(sample=name, line=LINES[name], chr=c[0], start=int(m.group(1)), end=int(m.group(2)),
                            kind=c[2].split(":")[1], filter=c[6], qual=c[5], cn=f.get("CN"), sm=float(f.get("SM", "nan"))))
    return out


def read_seg(path):
    rows = []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            c = line.rstrip("\r\n").split("\t")
            if len(c) > 3 and c[1].isdigit():
                rows.append((c[0], int(c[1]), int(c[2]), c[3]))
    return rows


hc = [x for n in LINES for x in read_cnv(n) if "highCN" in x["filter"]]
seg_all = [r for p in SEG for r in read_seg(p)]
table = []
for x in hc:
    length = x["end"] - x["start"] + 1
    others, exact = set(), set()
    for y in hc:
        if y["line"] != x["line"] and y["chr"] == x["chr"]:
            o = ov(x["start"], x["end"], y["start"], y["end"])
            if o / length >= .5 and o / (y["end"] - y["start"] + 1) >= .5:
                others.add(y["line"])
            if abs(x["start"] - y["start"]) <= 1000 and abs(x["end"] - y["end"]) <= 1000:
                exact.add(y["line"])
    in_bcr_abl = [g for g, (c, a, b) in BCR_ABL.items() if c == x["chr"] and ov(a, b, x["start"], x["end"])]
    if x["filter"] != "highCN":
        decision, reason = "keep_filtered", "also fails " + x["filter"].replace("highCN", "").strip(";")
    elif (exact or len(others) >= 2) and not in_bcr_abl:
        decision, reason = "keep_filtered", "recurrent: same ends in " + (",".join(sorted(exact)) or "none") + "; overlap in " + (",".join(sorted(others)) or "none")
    elif length < MIN_LEN:
        decision, reason = "keep_filtered", f"private but shorter than {MIN_LEN} bp"
    else:
        decision, reason = "rescue", "private" if not others else "overlaps other amplified line(s): " + ",".join(sorted(others))
    genes = sorted({g[3] for g in seg_all if g[0] == x["chr"] and ov(g[1], g[2], x["start"], x["end"])})
    table.append([x["sample"], x["line"], x["chr"], x["start"], x["end"], length, x["cn"], f"{x['sm']:.2f}", x["qual"], x["filter"],
                  ";".join(sorted(others)) or ".", ";".join(genes) or ".", decision, reason])
with open(os.path.join(os.path.dirname(HERE), "highcn_rescue.tsv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["sample", "line", "chr", "start", "end", "length", "CN", "SM", "QUAL", "FILTER", "recurrent_lines", "panel_genes", "decision", "reason"])
    w.writerows(table)
