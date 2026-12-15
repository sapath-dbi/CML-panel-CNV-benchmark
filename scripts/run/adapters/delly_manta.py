#!/usr/bin/env python3
import gzip
import os
import sys
from collections import Counter

src, lib, tool, dst = sys.argv[1:5]
op = gzip.open if src.endswith(".gz") else open
kept = Counter()
skip = Counter()
n_zero = 0
os.makedirs(os.path.dirname(dst), exist_ok=True)
with op(src, "rt") as fh, open(dst, "w") as o:
    for line in fh:
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        chrom, pos, filt, info = f[0], int(f[1]), f[6], f[7]
        d = dict(x.split("=", 1) if "=" in x else (x, True) for x in info.split(";"))
        svt = d.get("SVTYPE", ".")
        if svt not in ("DEL", "DUP"):
            skip[f"svtype_{svt}"] += 1
            continue
        if filt != "PASS":
            skip[f"{svt}_filter_notPASS"] += 1
            continue
        end = int(d["END"])
        start = pos + 1
        if end < start:
            n_zero += 1
            start = end
        o.write(f"{chrom}\t{start}\t{end}\t{'loss' if svt == 'DEL' else 'gain'}\tNA\t{lib}_{tool}\n")
        kept[svt] += 1
msg = f"[adapter] {lib}: kept={dict(kept)} skipped={dict(skip)} zero_span_records={n_zero}"
print(msg, file=sys.stderr)
with open(os.path.join(os.path.dirname(src), f"{lib}.skipped_counts.txt"), "w") as o:
    o.write(msg + "\n")
