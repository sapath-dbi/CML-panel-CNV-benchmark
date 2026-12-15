#!/usr/bin/env python3
import json
import os
import re
import sys
import time
import urllib.error
import urllib.request

import openpyxl

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
from data import SENSITIVITY

OUT = os.path.join(SENSITIVITY, "bv173_array")
KEEP = {"Gain": "gain", "Loss": "loss", "Hemizygous Loss": "loss", "Homozygous Loss": "loss"}
ws = openpyxl.load_workbook(os.environ["CML_BV173_ARRAY_TABLE"], read_only=True, data_only=True).worksheets[0]
rows = list(ws.iter_rows(values_only=True))
head = next(i for i, r in enumerate(rows) if "Event" in r and "Chromosome Region" in r)
col = {name: i for i, name in enumerate(rows[head]) if name}
responses = {}


def lift(ch, s, e):
    url = f"https://rest.ensembl.org/map/human/GRCh37/{ch}:{s}..{e}:1/GRCh38?content-type=application/json"
    req = urllib.request.Request(url, headers={"User-Agent": "cml-panel-benchmark/1.0"})
    for attempt in range(6):
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                data = json.load(r)["mappings"]
            break
        except (urllib.error.URLError, TimeoutError):
            time.sleep(20 * (attempt + 1))
    else:
        raise RuntimeError(f"{ch}:{s}-{e}")
    time.sleep(0.2)
    responses[f"{ch}:{s}-{e}"] = data
    blocks = sorted((b["mapped"]["start"], b["mapped"]["end"]) for b in data if b["mapped"]["seq_region_name"] == ch and b["mapped"]["strand"] == 1)
    return (blocks[0][0], blocks[-1][1]) if blocks else None


events, unmapped = [], []
for r in rows[head + 1:]:
    event = r[col["Event"]]
    if event not in KEEP:
        continue
    ch, s, e = re.match(r"chr(\w+):([\d,]+)-([\d,]+)", r[col["Chromosome Region"]]).groups()
    s, e = int(s.replace(",", "")), int(e.replace(",", ""))
    cn = re.search(r"\)x([\d~]+)$", r[col["ISCN Nomenclature"]]).group(1)
    pos = lift(ch, s, e)
    if pos is None:
        unmapped.append(f"chr{ch}:{s}-{e} {event}")
        continue
    events.append((f"chr{ch}", pos[0], pos[1], KEEP[event], cn, "BV173_array", s, e, f"{float(r[col['Aberrant Cell Fraction %']]):.1f}", event,
                   f"{float(r[col['Estimated Copy Number']]):.3f}", r[col["No of Probes"]], r[col["Mosaic"]]))
os.makedirs(OUT, exist_ok=True)
with open(os.path.join(OUT, "BV173.array.tsv"), "w", newline="\n", encoding="ascii") as fh:
    for row in events:
        fh.write("\t".join(map(str, row)) + "\n")
with open(os.path.join(OUT, "ensembl_map_GRCh37_to_GRCh38.json"), "w", newline="\n", encoding="ascii") as fh:
    json.dump(responses, fh, indent=1, sort_keys=True)
print(len(events), "events written;", "not mapped:", unmapped)
