import csv
import json
import os
import sys
import urllib.request

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
from data import SENSITIVITY, TRUTH, capture_targets, tsv

OUT = os.path.join(SENSITIVITY, "bv173_array")
GENES = ("IKZF1", "CDKN2A", "CDKN2B")
LOOKUP = os.path.join(OUT, "ensembl_lookup_genes_GRCh38.json")
if not os.path.exists(LOOKUP):
    found = {}
    for g in GENES:
        req = urllib.request.Request(f"https://rest.ensembl.org/lookup/symbol/homo_sapiens/{g}?content-type=application/json", headers={"User-Agent": "cml-panel-benchmark/1.0"})
        with urllib.request.urlopen(req, timeout=120) as r:
            found[g] = json.load(r)
    with open(LOOKUP, "w", newline="\n", encoding="ascii") as fh:
        json.dump(found, fh, indent=1, sort_keys=True)
lookup = json.load(open(LOOKUP, encoding="ascii"))
assert all(lookup[g]["assembly_name"] == "GRCh38" for g in GENES)
targets = capture_targets("V1")

rows = []
for g in GENES:
    c, gs, ge = "chr" + lookup[g]["seq_region_name"], lookup[g]["start"], lookup[g]["end"]
    rows.append([g, "gene (Ensembl GRCh38)", c, gs, ge, ge - gs + 1, "", "", "", "", "", "", "", "", sum(1 for s, e, n in targets.get(c, []) if s <= ge and e >= gs)])
    for r in tsv(TRUTH, "BV173.array.tsv"):
        if r[0] == c and int(r[1]) <= ge and int(r[2]) >= gs:
            rows.append([g, "SNP array", c, r[1], r[2], int(r[2]) - int(r[1]) + 1, r[3], r[9], r[4], r[10], r[6], r[7], int(r[7]) - int(r[6]) + 1, f"{r[11]} probes, ACF {r[8]}%, mosaic {r[12]}", ""])
    for r in tsv(TRUTH, "BV173.truth.tsv"):
        if r[0] == c and int(r[1]) <= ge and int(r[2]) >= gs:
            rows.append([g, "WGS", c, r[1], r[2], int(r[2]) - int(r[1]) + 1, r[3], "", r[4], "", "", "", "", "", ""])
with open(os.path.join(OUT, "loci_IKZF1_CDKN2A_CDKN2B.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["gene", "source", "chr", "start_grch38", "end_grch38", "length_grch38", "type", "array_event", "copy_number", "array_estimated_cn", "grch37_start", "grch37_end",
                "reported_length", "array_detail", "V1_targets_in_gene"])
    w.writerows(rows)
for r in rows:
    print(r)
