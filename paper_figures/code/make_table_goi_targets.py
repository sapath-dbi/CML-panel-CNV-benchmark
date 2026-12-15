import csv

from data import PANELS, capture_targets, out, tsv

PANEL = "V1"

targets = capture_targets(PANEL)
genes = sorted(r[0] for r in tsv(PANELS, "annotation", "GOI_genes.txt"))
spans = {}
for c, s, e, g, *_ in tsv(PANELS, "annotation", "GOI_genes.bed"):
    spans.setdefault(g, []).append((c, int(s) + 1, int(e)))
assert sorted(spans) == genes
rows = [{"Gene": g, "Capture targets": len({(c, s, e) for c, gs, ge in spans[g] for s, e, _ in targets.get(c, []) if s <= ge and e >= gs})} for g in genes]
with open(out("table_goi_targets.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, rows[0].keys())
    w.writeheader()
    w.writerows(rows)
print(len(rows), "genes;", sum(r["Capture targets"] > 0 for r in rows), "with capture targets;", sum(r["Capture targets"] for r in rows), "targets")
