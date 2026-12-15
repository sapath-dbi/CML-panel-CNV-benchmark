#!/usr/bin/env python3
import os
import sys

res, panel_bed, evdir, targets = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4].split()
os.makedirs(evdir, exist_ok=True)
starts = {(l.split("\t")[0], int(l.split("\t")[1])) for l in open(panel_bed)}
for lib in targets:
    src = f"{res}/normal/{lib}/{lib}_cnvs.tsv"
    if not os.path.exists(src):
        open(f"{evdir}/{lib}.tsv", "w").close()
        print(f"[adapter] {lib}: NO RESULT FILE from the tool; empty events", file=sys.stderr)
        continue
    gender = None
    rows = []
    for line in open(src):
        if line.startswith("##"):
            if "gender of sample:" in line:
                gender = line.split(":")[1].strip()
            continue
        if line.startswith("#") or not line.strip():
            continue
        rows.append(line.rstrip("\n").split("\t"))
    n_ref = 0
    ev = []
    for f in rows:
        chrom, st, en, cn = f[0], int(f[1]), int(f[2]), int(float(f[3]))
        if (chrom, st) not in starts:
            sys.exit(f"{lib}: start {chrom}:{st} is not a panel BED start; coordinate assumption wrong")
        exp = 2
        if chrom in ("chrX", "chrY"):
            exp = 1 if gender == "M" else 2
        if cn == exp:
            n_ref += 1
            continue
        ev.append((chrom, st + 1, en, "gain" if cn > exp else "loss", cn))
    order = {f"chr{i}": i for i in range(1, 23)}
    order.update(chrX=23, chrY=24)
    with open(f"{evdir}/{lib}.tsv", "w") as o:
        for chrom, s, e, c, cn in sorted(ev, key=lambda x: (order[x[0]], x[1], x[2])):
            o.write(f"{chrom}\t{s}\t{e}\t{c}\t{cn}\t{lib}_clincnv\n")
    print(f"[adapter] {lib}: tool_sex={gender} rows={len(rows)} events={len(ev)} cn_equals_expected={n_ref}", file=sys.stderr)
