import csv
import os

from data import LIBS, TOOLS, TRUTH, array_events, bench, capture_regions, coverage, on_target, out, tsv

MIN_OVERLAP = 0.5


def overlap(s1, e1, s2, e2):
    inter = min(e1, e2) - max(s1, s2) + 1
    return inter / (max(e1, e2) - min(s1, s2) + 1) if inter > 0 else 0.0


def calls(lib, tool, cap):
    found = []
    for name, inside in (("input.tsv", True), ("off_target.tsv", False)):
        part = [(c[0], int(c[1]), int(c[2]), c[3]) for c in tsv(bench(lib, tool), name) if c[3] in ("gain", "loss")]
        assert all(on_target(c[0], c[1], c[2], cap) == inside for c in part), (lib, tool, name)
        found += part
    return found


def outside_capture(call, cap):
    return not on_target(call[0], call[1], call[2], cap)


def label(lib, ev):
    c, s, e, kind = ev[:4]
    return f"{lib.replace('_V1', '').replace('OM9_22', 'OM9;22')} {c}:{s / 1e6:.2f}–{e / 1e6:.2f} Mb {kind}"


detail, array_detail = [], []
total = {tool: dict(calls=0, outside=0, outside_matched=0, events=[], array_outside=0, array_overlap=0, array_matched=0) for tool, _ in TOOLS}
for lib, name, panel in LIBS:
    cap = capture_regions(panel)
    gb = os.path.join(bench(lib, "cnvkit"), "jaccard", "gt_bedified")
    dropped = [(c, int(s), int(e), kind, cn) for c, s, e, kind, cn, *_ in tsv(gb, "dropped.intronic.tsv") + tsv(gb, "dropped.out_of_coverage.tsv")]
    line = lib.rsplit("_", 1)[0]
    wgs = [(r[0], int(r[1]), int(r[2]), r[3]) for r in tsv(TRUTH, line + ".truth.tsv")]
    for tool, _ in TOOLS:
        cs = calls(lib, tool, cap)
        total[tool]["calls"] += len(cs)
        total[tool]["outside"] += sum(outside_capture(c, cap) for c in cs)
        total[tool]["outside_matched"] += sum(outside_capture(c, cap) and any(w[0] == c[0] and w[3] == c[3] and overlap(c[1], c[2], w[1], w[2]) >= MIN_OVERLAP for w in wgs) for c in cs)
        if os.path.isfile(os.path.join(TRUTH, line + ".array.tsv")):
            array = [(r[0], int(r[1]), int(r[2]), r[3], r[4], r[8]) for r in array_events(line)]
            for c in cs:
                if not outside_capture(c, cap):
                    continue
                same = [a for a in array if a[0] == c[0] and a[3] == c[3]]
                best = max(((overlap(c[1], c[2], a[1], a[2]), a) for a in same), default=(0.0, None))
                total[tool]["array_outside"] += 1
                total[tool]["array_overlap"] += best[0] > 0
                total[tool]["array_matched"] += best[0] >= MIN_OVERLAP
                array_detail.append([lib, tool, c[0], c[1], c[2], c[3], c[2] - c[1] + 1,
                                     f"{best[1][0]}:{best[1][1]}-{best[1][2]} {best[1][4]} {best[1][5]}%" if best[0] > 0 else "",
                                     f"{best[0]:.3f}", f"{coverage([a[1:3] for a in same], c[1], c[2]):.3f}"])
        for ev in dropped:
            best = max(((overlap(c[1], c[2], ev[1], ev[2]), c) for c in cs if c[0] == ev[0] and c[3] == ev[3]), default=(0.0, None))
            if best[0] >= MIN_OVERLAP:
                total[tool]["events"].append(label(lib, ev))
                detail.append([lib, tool, ev[0], ev[1], ev[2], ev[3], ev[4], ev[2] - ev[1] + 1, f"{best[1][0]}:{best[1][1]}-{best[1][2]}", f"{best[0]:.3f}"])

header = ["Tool", "Detected CNVs", "Outside capture regions", "Precision outside capture regions", "WGS events outside capture matched", "Matched events"]
rows = [[name, total[tool]["calls"], total[tool]["outside"], f'{total[tool]["outside_matched"] / total[tool]["outside"]:.2f}' if total[tool]["outside"] else "–",
         len(total[tool]["events"]), "; ".join(total[tool]["events"]) or "–"] for tool, name in TOOLS]
with open(out("table_capture_gap.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(header)
    w.writerows(rows)
with open(out("table_capture_gap_events.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["library", "tool", "chr", "start", "end", "type", "cn", "length", "call", "overlap"])
    w.writerows(detail)
with open(out("table_capture_gap_array.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["Tool", "Events outside capture regions in BV173 and OM9;22", "Overlapping an SNP array event of the same type", "Matched to an SNP array event"])
    w.writerows([[name, total[tool]["array_outside"], total[tool]["array_overlap"], total[tool]["array_matched"]] for tool, name in TOOLS])
with open(out("table_capture_gap_array_events.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["library", "tool", "chr", "start", "end", "type", "length", "best_array_event", "overlap", "covered_by_array_events_of_same_type"])
    w.writerows(array_detail)
for r in rows:
    print(r)
for tool, name in TOOLS:
    print(name, "array", total[tool]["array_outside"], total[tool]["array_overlap"], total[tool]["array_matched"])
