import csv
from math import comb

from data import LIBS, TOOLS, assessable_truth, out, scored_calls, shared_events

PANEL = "V1"
BATCH = [lib for lib, _, panel in LIBS if panel == PANEL]


def fisher(a, b, c, d):
    n, k = a + b + c + d, a + c
    weight = lambda x: comb(a + b, x) * comb(c + d, k - x)
    observed = weight(a)
    return sum(w for w in (weight(x) for x in range(max(0, k - c - d), min(a + b, k) + 1)) if w <= observed * (1 + 1e-9)) / comb(n, k)


events = {(lib, k): (e[3], shared) for lib in BATCH for k, (e, shared) in enumerate(zip(assessable_truth(lib), shared_events(lib, BATCH)))}
rows = []
for tool, label in TOOLS:
    found = {(lib, k) for lib in BATCH for c in scored_calls(lib, tool) for k in c["truth"]}
    for name, kinds in (("gains and losses", ("gain", "loss")), ("gains", ("gain",)), ("losses", ("loss",))):
        shared = [key for key, (kind, s) in events.items() if kind in kinds and s]
        unique = [key for key, (kind, s) in events.items() if kind in kinds and not s]
        a, c = sum(key in found for key in shared), sum(key in found for key in unique)
        rows.append([label, name, len(shared), a, f"{100 * a / len(shared):.1f}", len(unique), c, f"{100 * c / len(unique):.1f}", f"{fisher(a, len(shared) - a, c, len(unique) - c):.4f}"])
with open(out("table_batch_shared_events.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["Tool", "Events", "Shared events", "Shared events detected", "Shared events detected (%)", "Unique events", "Unique events detected", "Unique events detected (%)",
                "Fisher exact test, two-sided p"])
    w.writerows(rows)
for r in rows:
    print(r)
