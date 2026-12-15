#!/usr/bin/env python3
import os
import re
import sys

import openpyxl

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from ensembl_lift import lift, load, save

CACHE = os.path.join(HERE, "ensembl", "OM9_22_GRCh37_to_GRCh38.json")
ws = openpyxl.load_workbook(os.environ["CML_OM9_ARRAY_TABLE"], read_only=True, data_only=True).worksheets[0]
rows = list(ws.iter_rows(values_only=True))
col = {name: i for i, name in enumerate(rows[0])}
cache = load(CACHE)

events, unmapped = [], []
for r in rows[1:]:
    event = r[col["Event"]]
    if event not in ("Gain", "Loss", "Homozygous Loss"):
        continue
    ch, s, e = re.match(r"chr(\w+):([\d,]+)-([\d,]+)", r[col["Chromosome Region"]]).groups()
    s, e = int(s.replace(",", "")), int(e.replace(",", ""))
    cn = re.search(r"x(\d+)$", r[col["ISCN Nomenclature"]]).group(1)
    pos = lift(ch, s, e, cache)
    if pos is None:
        unmapped.append(f"chr{ch}:{s}-{e}")
        continue
    events.append((f"chr{ch}", pos[0], pos[1], "gain" if event == "Gain" else "loss", cn, "OM9_22_array", s, e, f"{float(r[col['Aberrant Cell Fraction %']]):.1f}", pos[2]))
save(CACHE, cache)
with open(os.path.join(HERE, "..", "OM9_22.array.tsv"), "w", newline="\n", encoding="ascii") as fh:
    for row in events:
        fh.write("\t".join(map(str, row)) + "\n")
print(len(events), "events written;", "not mapped:", unmapped, "; events with mapped blocks left out:", sum(row[-1] > 0 for row in events))
