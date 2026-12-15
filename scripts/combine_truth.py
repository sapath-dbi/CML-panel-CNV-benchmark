import os

from data import PANELS, SCORING_TRUTH, TRUTH, array_events, copies, coverage, merged, scoring_truth, tsv

LINES = ("BV173", "K562", "KCL22", "OM9_22")
PANEL = "V1"
MIN_COVERAGE = 0.5

capture = {}
for c, s, e, *_ in tsv(PANELS, PANEL + ".bed"):
    capture.setdefault(c, []).append((int(s) + 1, int(e)))
capture = {c: merged(v) for c, v in capture.items()}

os.makedirs(SCORING_TRUTH)
added = [["line", "chr", "start", "end", "type", "array_cn", "scored_cn", "aberrant_cell_fraction_pct", "coverage_by_wgs"]]
for line in LINES:
    wgs = tsv(TRUTH, line + ".truth.tsv")
    rows = [r[:6] for r in wgs]
    if os.path.isfile(os.path.join(TRUTH, line + ".array.tsv")):
        by_type = {}
        for r in wgs:
            by_type.setdefault((r[0], r[3]), []).append((int(r[1]), int(r[2])))
        for r in array_events(line):
            s, e = int(r[1]), int(r[2])
            if not any(s <= ce and e >= cs for cs, ce in capture.get(r[0], [])):
                continue
            cov = coverage(by_type.get((r[0], r[3]), []), s, e)
            if cov >= MIN_COVERAGE:
                continue
            rows.append([r[0], r[1], r[2], r[3], str(copies(r[3], r[4])), r[5]])
            added.append([line, r[0], r[1], r[2], r[3], r[4], str(copies(r[3], r[4])), r[8], f"{cov:.3f}"])
    with open(scoring_truth(line), "w", newline="\n", encoding="ascii") as fh:
        for r in rows:
            fh.write("\t".join(r) + "\n")
    print(line, "WGS events", len(wgs), "array-only events added", len(rows) - len(wgs))
with open(os.path.join(SCORING_TRUTH, "array_only_events.tsv"), "w", newline="\n", encoding="utf-8") as fh:
    for r in added:
        fh.write("\t".join(r) + "\n")
