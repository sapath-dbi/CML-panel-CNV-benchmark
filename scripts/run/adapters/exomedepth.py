#!/usr/bin/env python3
import csv
import os
import sys

raw, evdir, targets = sys.argv[1], sys.argv[2], sys.argv[3].split()
os.makedirs(evdir, exist_ok=True)
MAP = {"deletion": "loss", "duplication": "gain"}
for lib in targets:
    src = f"{raw}/{lib}.calls.tsv"
    rows = []
    if os.path.getsize(src) > 0:
        with open(src, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                rows.append((r["chromosome"], int(float(r["start"])), int(float(r["end"])), MAP[r["type"]]))
    order = {f"chr{i}": i for i in range(1, 23)}
    order.update(chrX=23, chrY=24)
    with open(f"{evdir}/{lib}.tsv", "w") as o:
        for chrom, s, e, c in sorted(rows, key=lambda x: (order[x[0]], x[1], x[2])):
            o.write(f"{chrom}\t{s}\t{e}\t{c}\tNA\t{lib}_exomedepth\n")
    print(f"[adapter] {lib}: {len(rows)} events", file=sys.stderr)
