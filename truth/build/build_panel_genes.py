#!/usr/bin/env python3
import os
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
PROD = os.path.dirname(HERE)
RS = os.environ["CML_REFSEQ"]
SEG = {"V1": os.environ["CML_PANEL_SEG"]}
ANNOTATION = {"V1": os.path.join(PROD, "panels", "annotation")}

genes = [l for l in open(os.path.join(RS, "refseq_canonical_hg38.bed"), encoding="utf-8")]
exons = [l for l in open(os.path.join(RS, "refseq_canonical_exons_hg38.bed"), encoding="utf-8")]
for panel, seg in SEG.items():
    names = {c[3] for c in (l.rstrip("\r\n").split("\t") for l in open(seg, encoding="utf-8")) if len(c) > 3}
    g = [l for l in genes if l.split("\t")[3] in names]
    x = [l for l in exons if l.split("\t")[3] in names]
    cnt = Counter(l.split("\t")[3] for l in g)
    os.makedirs(ANNOTATION[panel], exist_ok=True)
    open(os.path.join(ANNOTATION[panel], f"{panel}_genes.bed"), "w", newline="\n").writelines(g)
    open(os.path.join(ANNOTATION[panel], f"{panel}_exons.bed"), "w", newline="\n").writelines(x)
    print(panel, "panel genes", len(names), "gene rows", len(g), "exon rows", len(x), "missing", sorted(names - set(cnt)), "duplicated", {k: v for k, v in cnt.items() if v > 1})
