import csv
import os

from data import SENSITIVITY, TOOLS, out

RULES = [("jaccard_0.3", "Jaccard 0.3"), ("jaccard_0.5", "Jaccard 0.5"), ("jaccard_0.7", "Jaccard 0.7"), ("reciprocal_0.5", "Reciprocal 0.5")]

ranking = {(r["setting"], r["tool"]): r for r in csv.DictReader(open(os.path.join(SENSITIVITY, "match_threshold", "ranking.csv"), encoding="utf-8"))}
header = ["Caller"] + [f"{label} {k}" for _, label in RULES for k in ("TP", "FN", "FP", "precision", "recall", "F1", "rank")]
rows = []
for tool, name in TOOLS:
    row = [name]
    for key, _ in RULES:
        r = ranking[(key, tool)]
        row += [r["TP"], r["FN"], r["FP"], r["precision"], r["recall"], r["f1"], r["rank_by_f1"]]
    rows.append(row)
with open(out("table_match_threshold.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(header)
    w.writerows(rows)
