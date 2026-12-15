#!/usr/bin/env python3
import csv
import os
import sys

raw, evdir, targets = sys.argv[1], sys.argv[2], sys.argv[3].split()
os.makedirs(evdir, exist_ok=True)
for lib in targets:
    rows = list(csv.DictReader(open(f"{raw}/{lib}.result.tsv", newline=""), delimiter="\t"))
    ev = []
    prev_row_in_event = False
    last_chrom = None
    last_start = -1
    for r in rows:
        chrom, st, en = r["Chr"], int(float(r["Start"])), int(float(r["End"]))
        if chrom == last_chrom and st < last_start:
            sys.exit(f"{lib}: result table not position sorted at {chrom}:{st}")
        last_chrom, last_start = chrom, st
        lab = r["CN"].strip()
        if not lab.startswith("CN"):
            sys.exit(f"{lib}: unexpected CN label {lab!r} at {chrom}:{st}")
        cn = int(lab[2:])
        if cn == 2:
            prev_row_in_event = False
            continue
        if prev_row_in_event and ev[-1][0] == chrom and ev[-1][3] == cn:
            ev[-1][2] = en
            ev[-1][4] += 1
        else:
            ev.append([chrom, st, en, cn, 1])
        prev_row_in_event = True
    order = {f"chr{i}": i for i in range(1, 23)}
    order.update(chrX=23, chrY=24)
    with open(f"{evdir}/{lib}.tsv", "w") as o:
        for chrom, st, en, cn, _n in sorted(ev, key=lambda x: (order[x[0]], x[1], x[2])):
            o.write(f"{chrom}\t{st + 1}\t{en}\t{'gain' if cn > 2 else 'loss'}\t{cn}\t{lib}_panelcn_mops\n")
    nt = sum(e[4] for e in ev)
    print(f"[adapter] {lib}: rows={len(rows)} nonCN2_targets={nt} joined_events={len(ev)}", file=sys.stderr)
