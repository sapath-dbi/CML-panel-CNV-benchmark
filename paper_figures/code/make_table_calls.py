import csv

from data import LIBS, TOOLS, bench, out, results, tsv

scored = {(r["tool"], r["library"]): r["calls_submitted"] for r in results("by_library") if r["type"] == "all"}
off = {(tool, lib): len(tsv(bench(lib, tool), "off_target.tsv")) for tool, _ in TOOLS for lib, _, _ in LIBS}
header = ["Tool"] + [name for _, name, _ in LIBS] + ["Total"]
for name, counts in (("table_calls.csv", {k: scored[k] + off[k] for k in scored}), ("table_calls_in_capture.csv", scored)):
    rows = []
    for tool, label in TOOLS:
        values = [counts[(tool, lib)] for lib, _, _ in LIBS]
        rows.append([label] + [f"{v:,}" for v in values] + [f"{sum(values):,}"])
    with open(out(name), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(rows)
    print(name)
    for r in rows:
        print(r)
