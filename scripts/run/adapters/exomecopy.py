#!/usr/bin/env python3
import csv
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
import adapters

raw, evdir, targets, bed, xy = sys.argv[1], sys.argv[2], sys.argv[3].split(), sys.argv[4], sys.argv[5].split()
regions = adapters.bed_regions(bed)
os.makedirs(evdir, exist_ok=True)
for lib in targets:
    sex = "XY" if lib in xy else "XX"
    n_norm = 0
    rows = []
    with open(f"{raw}/{lib}.segments.tsv", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            chrom, cn = r["chr"], int(float(r["copy.count"]))
            if adapters.expected(chrom, sex) != int(float(r["d"])):
                sys.exit(f"{lib}: d={r['d']} on {chrom} does not match donor sex {sex}")
            for s, e, par in adapters.pieces(chrom, int(float(r["start"])), int(float(r["end"])), sex, regions):
                k = adapters.state(chrom, cn, sex, par)
                if k is None:
                    n_norm += 1
                    continue
                rows.append((chrom, s, e, k, cn))
    order = {f"chr{i}": i for i in range(1, 23)}
    order.update(chrX=23, chrY=24)
    with open(f"{evdir}/{lib}.tsv", "w") as o:
        for chrom, s, e, c, cn in sorted(rows, key=lambda x: (order[x[0]], x[1], x[2])):
            o.write(f"{chrom}\t{s}\t{e}\t{c}\t{cn}\t{lib}_exomecopy\n")
    print(f"[adapter] {lib}: sex={sex} events={len(rows)} normal_segments_dropped={n_norm}", file=sys.stderr)
