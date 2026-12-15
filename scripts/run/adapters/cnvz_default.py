#!/usr/bin/env python3
import csv
import sys

src, dst, lib = sys.argv[1], sys.argv[2], sys.argv[3]
calls = []
with open(src, newline="", encoding="utf-8") as fh:
    for r in csv.DictReader(fh):
        kind = "gain" if float(r["zscore"]) > 0 else "loss"
        chrom, start, end, idx = r["Column1"], int(r["Column2"]) + 1, int(r["Column3"]), int(r["idx"])
        if calls and calls[-1][0] == chrom and calls[-1][3] == kind and calls[-1][4] == idx - 1:
            calls[-1][2], calls[-1][4] = max(calls[-1][2], end), idx
        else:
            calls.append([chrom, start, end, kind, idx])
with open(dst, "w", newline="\n", encoding="ascii") as o:
    for chrom, start, end, kind, _ in calls:
        o.write(f"{chrom}\t{start}\t{end}\t{kind}\tNA\t{lib}_cnvz_default\n")
print(f"[adapter] {lib}: {len(calls)} events", file=sys.stderr)
