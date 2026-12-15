#!/usr/bin/env python3
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ANNOTATION = os.path.join(HERE, "..", "panels", "annotation")
names = [l.strip() for l in open(os.path.join(ANNOTATION, "GOI_genes.txt"), encoding="utf-8") if l.strip()]
rows = [l for l in open(os.path.join(os.environ["CML_REFSEQ"], "refseq_canonical_hg38.bed"), encoding="utf-8") if l.split("\t")[3] in names]
found = [l.split("\t")[3] for l in rows]
assert len(names) == len(set(names)) and sorted(found) == sorted(names), sorted(set(names) ^ set(found))
with open(os.path.join(ANNOTATION, "GOI_genes.bed"), "w", newline="\n", encoding="ascii") as fh:
    fh.writelines(rows)
print(len(names), "genes of interest;", len(rows), "gene rows written")
