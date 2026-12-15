#!/usr/bin/env python3
import os
import sys

src, evdir, targets = sys.argv[1], sys.argv[2], sys.argv[3].split()
os.makedirs(evdir, exist_ok=True)
MAP = {"deletion": "loss", "duplication": "gain"}
rows = {t: [] for t in targets}
seen = {}
for line in open(src):
    f = line.rstrip("\n").split("\t")
    if not line.strip() or f[0].lower().startswith("chromosome"):
        continue
    lib = os.path.basename(f[9]).split(".coverageBinner")[0]
    seen[lib] = seen.get(lib, 0) + 1
    if lib in rows:
        rows[lib].append((f[0], int(f[1]) + 1, int(f[2]), MAP[f[3].strip().lower()]))
order = {f"chr{i}": i for i in range(1, 23)}
order.update(chrX=23, chrY=24)
for lib, ev in rows.items():
    with open(f"{evdir}/{lib}.tsv", "w") as o:
        for chrom, s, e, c in sorted(ev, key=lambda x: (order[x[0]], x[1], x[2])):
            o.write(f"{chrom}\t{s}\t{e}\t{c}\tNA\t{lib}_savvycnv\n")
    print(f"[adapter] {lib}: {len(ev)} events", file=sys.stderr)
print(f"[adapter] rows per library in raw list: {seen}", file=sys.stderr)
