import csv

from data import LIBS, SHORT, assessable_truth, capture_targets, describe_events, joined_calls, out, scored_calls

CALLERS = [("clincnv", "ClinCNV"), ("decon", "DECoN"), ("exomedepth", "ExomeDepth")]
ORDER = {f"chr{i}": i for i in range(1, 23)}
ORDER.update(chrX=23, chrY=24)


def spans(group, tool):
    return "; ".join(f'{c["start"]}–{c["end"]}' + ("" if c["tp"] else "*") for c in sorted(group, key=lambda c: c["start"]) if c["tool"] == tool)


rows = []
tally = {}
for lib, _, panel in LIBS:
    truth = assessable_truth(lib)
    targets = capture_targets(panel)
    for g in joined_calls([c for tool, _ in CALLERS for c in scored_calls(lib, tool)]):
        members = tuple(name for tool, name in CALLERS if any(c["tool"] == tool for c in g))
        matched = sorted(set().union(*(c["truth"] for c in g)))
        t = tally.setdefault(members, dict(groups=0, with_tp=0, all_tp=0, events=0))
        t["groups"] += 1
        t["with_tp"] += any(c["tp"] for c in g)
        t["all_tp"] += all(c["tp"] for c in g)
        t["events"] += len(matched)
        if len(members) < len(CALLERS):
            continue
        chrom = g[0]["chr"]
        events, genes = describe_events([truth[k] for k in matched], targets)
        rows.append((ORDER[chrom], min(c["start"] for c in g), [SHORT[lib], chrom, g[0]["type"], events, genes] + [spans(g, tool) for tool, _ in CALLERS]))
order = {SHORT[lib]: k for k, (lib, _, _) in enumerate(LIBS)}
rows = [r for _, _, r in sorted(rows, key=lambda r: (order[r[2][0]], r[0], r[1]))]
with open(out("table_shared_calls.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["Cell line", "Chromosome", "Type", "WGS events matched", "Genes"] + [name for _, name in CALLERS])
    w.writerows(rows)
with open(out("table_shared_calls_groups.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["Callers in the group", "Groups", "Groups with a true-positive call", "Groups with only true-positive calls", "Assessable truth events matched"])
    for members in sorted(tally, key=lambda m: (-len(m), m)):
        t = tally[members]
        w.writerow([" + ".join(members), t["groups"], t["with_tp"], t["all_tp"], t["events"]])
for r in rows:
    print(r)
