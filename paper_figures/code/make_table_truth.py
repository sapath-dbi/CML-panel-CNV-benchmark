import csv

from data import LIBS, array_events, bench, capture_targets, clip_to_capture, out, truth_stats, tsv

ARRAYS = [("BV173", "BV173"), ("OM9;22", "OM9_22")]
PANEL = "V1"
LENGTHS = [("10–100 kb", 10 ** 4, 10 ** 5), ("100 kb–1 Mb", 10 ** 5, 10 ** 6), ("≥1 Mb", 10 ** 6, 10 ** 12)]


def row(platform, line, kinds, lengths):
    bins = [sum(lo <= x < hi for x in lengths) for _, lo, hi in LENGTHS]
    assert set(kinds) <= {"gain", "loss"} and sum(bins) == len(kinds) == len(lengths)
    return [platform, line, kinds.count("gain"), kinds.count("loss"), len(kinds), *bins]


rows = []
for lib, name, panel in LIBS:
    origin = [r for r in tsv(bench(lib, "cnvkit"), "jaccard", "gt_bedified", "bedified.origin.tsv") if not r[7].endswith("_array")]
    assert [r[:4] for r in origin] == [e[:4] for e in truth_stats(lib, panel, wgs_only=True)["events"]]
    rows.append(row("WGS", name, [r[3] for r in origin], [int(r[5]) - int(r[4]) + 1 for r in origin]))
targets = capture_targets(PANEL)
for line, name in ARRAYS:
    events = [r for r in array_events(name) if clip_to_capture(r[0], int(r[1]), int(r[2]), targets)]
    rows.append(row("SNP array", line, [r[3] for r in events], [int(r[7]) - int(r[6]) + 1 for r in events]))

with open(out("table_truth.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["Platform", "Cell line", "Gains", "Losses", "Total"] + [n for n, _, _ in LENGTHS])
    w.writerows(rows)
for r in rows:
    print(r)
