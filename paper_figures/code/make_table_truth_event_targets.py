import csv
import os
import statistics

from data import DERIVED, LIBS, TOOLS, bench, capture_targets, out, tsv

T = capture_targets("V1")
ORDER = [tool for tool, _ in TOOLS]
NAMES = dict(TOOLS)
MARK = "✓"


def read(name):
    with open(out(name), encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def number(x):
    return f"{x:.2f}".rstrip("0").rstrip(".")


listed = read("table_truth_events.csv")
focal = {(r["Cell line"], r["Region"]): int(r["Targets"]) for r in read("table_goi_detection.csv") if r["Cell line"] != "Events detected"}
rows = []
for lib, name, _ in LIBS:
    origin = tsv(bench(lib, "cnvkit"), "jaccard", "gt_bedified", "bedified.origin.tsv")
    missed = {}
    for tool in ORDER:
        fn = tsv(bench(lib, tool), "jaccard", "eval_overlap", "fn.tsv")
        for r in fn:
            k = int(r[0][1:]) - 1
            assert tuple(origin[k][:4]) == (r[1], r[2], r[3], r[4]), (lib, tool)
        missed[tool] = {int(r[0][1:]) - 1 for r in fn}
    for k, (c, s, e, kind, raw_s, raw_e, cn, *_) in enumerate(origin):
        n = sum(1 for a, b, _ in T.get(c, []) if a <= int(e) and b >= int(s))
        assert n > 0
        position = f"{c}:{int(raw_s):,}–{int(raw_e):,}"
        detected = [tool for tool in ORDER if k not in missed[tool]]
        rows.append(dict(line=name, position=position, kind=kind, cn=cn, targets=n, focal=(name, position) in focal, detected=detected, chrom=c, start=int(s)))

order = lambda c: int(c[3:]) if c[3:].isdigit() else {"X": 23, "Y": 24}[c[3:]]
lines = [name for _, name, _ in LIBS]
rows.sort(key=lambda r: (lines.index(r["line"]), order(r["chrom"]), r["start"]))
assert [(r["line"], r["position"]) for r in rows] == [(r["Cell line"], r["Position (GRCh38)"]) for r in listed]
assert [r["targets"] for r in rows] == [int(r["Probes (n)"]) for r in listed]
assert len({(r["line"], r["position"]) for r in rows}) == len(rows) and sum(r["focal"] for r in rows) == len(focal)
assert all(r["kind"] == "loss" and r["targets"] == focal[(r["line"], r["position"])] for r in rows if r["focal"])

with open(out("table_truth_event_targets.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["Cell line", "Position (GRCh38)", "Type", "Copy number (WGS)", "Capture targets", "Table 3 event"] + [NAMES[t] for t in ORDER] + ["Callers"])
    for r in rows:
        w.writerow([r["line"], r["position"], r["kind"].capitalize(), r["cn"], r["targets"], "Yes" if r["focal"] else "No"] + [MARK if t in r["detected"] else "" for t in ORDER] + [len(r["detected"])])

groups = [("Gains", lambda r: r["kind"] == "gain"), ("Losses", lambda r: r["kind"] == "loss")]
groups += [(f"Gains, copy number {cn}", lambda r, cn=cn: r["kind"] == "gain" and r["cn"] == cn) for cn in sorted({r["cn"] for r in rows if r["kind"] == "gain"}, key=int)]
groups += [(f"Losses, copy number {cn}", lambda r, cn=cn: r["kind"] == "loss" and r["cn"] == cn) for cn in sorted({r["cn"] for r in rows if r["kind"] == "loss"}, key=int)]
groups += [("Losses in Table 3", lambda r: r["kind"] == "loss" and r["focal"]), ("Other losses", lambda r: r["kind"] == "loss" and not r["focal"])]
with open(out("table_truth_event_targets_summary.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["Truth events", "Events", "Median capture targets", "Lower quartile", "Upper quartile", "Fewest capture targets", "Most capture targets", "Mean capture targets"])
    for label, keep in groups:
        n = sorted(r["targets"] for r in rows if keep(r))
        q = statistics.quantiles(n, n=4, method="inclusive")
        w.writerow([label, len(n), number(statistics.median(n)), number(q[0]), number(q[2]), n[0], n[-1], f"{statistics.mean(n):.1f}"])

pooled = {r["tool"]: int(r["TP"]) for r in csv.DictReader(open(os.path.join(DERIVED, "metrics_pooled_by_tool.csv"), encoding="utf-8")) if r["type"] == "all"}
table3 = [r for r in read("table_goi_detection.csv") if r["Cell line"] == "Events detected"][0]
parts = [("Gains", lambda r: r["kind"] == "gain"), ("Losses in Table 3", lambda r: r["kind"] == "loss" and r["focal"]), ("Other losses", lambda r: r["kind"] == "loss" and not r["focal"])]
with open(out("table_truth_event_detection_groups.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["Caller"] + ["%s (n = %d)" % (label, sum(keep(r) for r in rows)) for label, keep in parts])
    for tool in ORDER:
        counts = [sum(keep(r) and tool in r["detected"] for r in rows) for _, keep in parts]
        assert sum(counts) == pooled[tool] and counts[1] == int(table3[NAMES[tool]]), tool
        w.writerow([NAMES[tool]] + counts)
print(len(rows), "truth events;", sum(r["focal"] for r in rows), "in Table 3")
