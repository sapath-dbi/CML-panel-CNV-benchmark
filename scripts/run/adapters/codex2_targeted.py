#!/usr/bin/env python3
import csv
import os
import sys

src, evdir, targets = sys.argv[1], sys.argv[2], sys.argv[3].split()
os.makedirs(evdir, exist_ok=True)
rows = {t: [] for t in targets}
seen = {}
for r in csv.DictReader(open(src, newline=""), delimiter="\t"):
    lib = r["sample_name"]
    seen[lib] = seen.get(lib, 0) + 1
    if lib in rows:
        c = {"del": "loss", "dup": "gain"}[r["cnv"]]
        rows[lib].append((r["chr"], int(float(r["st_bp"])) + 1, int(float(r["ed_bp"])), c, f'{float(r["copy_no"]):.2f}'))
order = {f"chr{i}": i for i in range(1, 23)}
order.update({"chrX": 23, "chrY": 24})
for lib, ev in rows.items():
    with open(f"{evdir}/{lib}.tsv", "w") as o:
        for chrom, s, e, c, cn in sorted(ev, key=lambda x: (order[x[0]], x[1])):
            o.write(f"{chrom}\t{s}\t{e}\t{c}\t{cn}\t{lib}_codex2\n")
    print(f"[adapter] {lib}: {len(ev)} events", file=sys.stderr)
print(f"[adapter] rows per library in raw table: {seen}", file=sys.stderr)
