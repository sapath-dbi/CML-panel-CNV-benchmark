import csv
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
from data import SENSITIVITY, TRUTH, coverage, tsv

OUT = os.path.join(SENSITIVITY, "bv173_array")
MIN_COVERAGE = 0.5
maps = json.load(open(os.path.join(OUT, "ensembl_map_GRCh37_to_GRCh38.json"), encoding="ascii"))
wgs = {}
for c, s, e, kind, *_ in tsv(TRUTH, "BV173.truth.tsv"):
    wgs.setdefault((c, kind), []).append((int(s), int(e)))
events = {(r["chr"], r["source_start"], r["source_end"]): r for r in csv.DictReader(open(os.path.join(OUT, "table_wgs_array_events.csv"), encoding="utf-8")) if r["set"] == "array"}

rows = []
for c, s, e, kind, cn, _, s37, e37, *_ in tsv(OUT, "BV173.array.tsv"):
    blocks = sorted(((b["original"]["start"], b["mapped"]["start"], b["mapped"]["end"]) for b in maps[f"{c[3:]}:{s37}-{e37}"] if b["mapped"]["seq_region_name"] == c[3:] and b["mapped"]["strand"] == 1))
    out_of_order = [b for i, b in enumerate(blocks) if (i and b[1] < blocks[i - 1][2]) or (i + 1 < len(blocks) and b[2] > blocks[i + 1][1])]
    ev = events[(c, s37, e37)]
    if not out_of_order or ev["overlaps_capture_region"] != "yes":
        continue
    kept = [b for b in blocks if b not in out_of_order]
    a, z = kept[0][1], kept[-1][2]
    cov = coverage(wgs.get((c, kind), []), a, z)
    rows.append([c, s, e, kind, cn, s37, e37, int(e37) - int(s37) + 1, int(e) - int(s) + 1, len(blocks), len(out_of_order), "; ".join(f"{b[1]}-{b[2]}" for b in out_of_order),
                 a, z, z - a + 1, ev["overlaps_capture_region"], ev["coverage_by_other_platform"], ev["supported"], f"{cov:.3f}", "yes" if cov >= MIN_COVERAGE else "no"])
with open(os.path.join(OUT, "lift_out_of_order_blocks.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["chr", "start", "end", "type", "cn", "grch37_start", "grch37_end", "reported_length", "grch38_span", "mapped_blocks", "out_of_order_blocks", "out_of_order_grch38",
                "start_without_them", "end_without_them", "span_without_them", "overlaps_capture_region", "coverage_by_wgs", "supported", "coverage_by_wgs_without_them", "supported_without_them"])
    w.writerows(rows)
for r in rows:
    print(r)
