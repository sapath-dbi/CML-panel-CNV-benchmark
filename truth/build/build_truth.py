#!/usr/bin/env python3
import csv
import os
import re
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
PROD = os.path.dirname(HERE)
DR = os.environ["CML_DRAGEN_VCF"]
FILES = dict(l.rstrip("\n").split("\t") for l in open(os.environ["CML_WGS_NAMES"], encoding="utf-8") if l.strip())
LINES = {"BV173": ("BV173_WGS", "XY"), "K562": ("K562_WGS", "XX"), "KCL22": ("KCL22_WGS", "XX"), "OM9_22": ("OM9_22_WGS", "XX")}
PRIMARY = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}
PAR = [(10001, 2781479), (155701383, 156030895)]

rescued = {(r["sample"], r["chr"], r["start"], r["end"]) for r in csv.DictReader(open(os.path.join(PROD, "highcn_rescue.tsv"), encoding="utf-8"), delimiter="\t")
           if r["decision"] == "rescue"}


def expected(chrom, sex):
    if chrom == "chrY":
        return 1 if sex == "XY" else 0
    if chrom == "chrX":
        return 1 if sex == "XY" else 2
    return 2


def pieces(chrom, s, e, sex):
    if chrom != "chrX" or sex != "XY":
        return [(s, e, expected(chrom, sex))]
    out, pos = [], s
    for ps, pe in PAR:
        if pe < pos or ps > e:
            continue
        if ps > pos:
            out.append((pos, ps - 1, 1))
        out.append((max(pos, ps), min(e, pe), 2))
        pos = min(e, pe) + 1
    if pos <= e:
        out.append((pos, e, 1))
    return out


for line, (name, sex) in LINES.items():
    keep, c = [], Counter()
    for raw in open(os.path.join(DR, FILES[name] + ".cnv.vcf"), encoding="utf-8", errors="replace"):
        if raw.startswith("#"):
            continue
        f = raw.rstrip("\n").split("\t")
        kind = f[2].split(":")[1]
        if kind == "REF":
            continue
        c["gain_loss_records"] += 1
        m = re.search(r":(\d+)-(\d+)$", f[2])
        s, e = m.group(1), m.group(2)
        fmt = dict(zip(f[8].split(":"), f[9].split(":")))
        cn = fmt.get("CN", ".")
        is_rescued = (name, f[0], s, e) in rescued
        if f[6] != "PASS" and not is_rescued:
            c["dropped_filter"] += 1
            continue
        if f[0] not in PRIMARY:
            c["dropped_contig"] += 1
            continue
        parts = pieces(f[0], int(s), int(e), sex)
        kept = [(a, b) for a, b, base in parts if not (cn.isdigit() and int(cn) == base)]
        if not kept:
            c["dropped_sex_baseline"] += 1
            continue
        if len(kept) < len(parts):
            c["clipped_at_par_boundary"] += 1
        else:
            kept = [(int(s), int(e))]
        c["rescued_highCN" if is_rescued else "pass"] += 1
        keep += [(f[0], a, b, "gain" if kind == "GAIN" else "loss", cn, name) for a, b in kept]
    keep.sort(key=lambda r: (int(r[0][3:]) if r[0][3:].isdigit() else 99 + ord(r[0][3]), r[1]))
    with open(os.path.join(PROD, f"{line}.truth.tsv"), "w", newline="\n", encoding="ascii") as fh:
        for r in keep:
            fh.write("\t".join(map(str, r)) + "\n")
    print(line, name, sex, "truth events:", len(keep), dict(Counter(r[3] for r in keep)), dict(c))
