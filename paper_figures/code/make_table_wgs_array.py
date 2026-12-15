import csv
import statistics

from data import MIN_FRACTION, PANELS, TRUTH, array_events, bench, coverage, from_array, merged, out, tsv

LIB, PANEL = "OM9_22_V1", "V1"
MIN_COVERAGE = 0.5
LENGTH_GROUPS = [("Shorter than 10 kb", 0, 10 ** 4), ("10 kb to <100 kb", 10 ** 4, 10 ** 5), ("100 kb to <1 Mb", 10 ** 5, 10 ** 6), ("1 Mb or longer", 10 ** 6, 10 ** 12)]
FRACTION_GROUPS = [("Aberrant cell fraction 70% or higher", 70, 101), ("Aberrant cell fraction 50% to <70%", MIN_FRACTION, 70)]


def by_type(events):
    out = {}
    for ev in events:
        out.setdefault((ev["chr"], ev["type"]), []).append((ev["start"], ev["end"]))
    return out


def event(c, s, e, kind, cn, source=None, fraction=None):
    s, e = int(s), int(e)
    src = (int(source[0]), int(source[1])) if source else None
    return dict(chr=c, start=s, end=e, type=kind, cn=cn, source=src, fraction=fraction, length=e - s + 1)


def line(comparison, group, events):
    n = len(events)
    sup = sum(ev["supported"] for ev in events)
    lengths = [ev["length"] for ev in events]
    return [comparison, group, n, sup, f"{100 * sup / n:.1f}", f"{min(lengths) / 1000:.1f}", f"{statistics.median(lengths) / 1000:.1f}"]


def grouped(comparison, events, groups, key):
    out = []
    for name, lo, hi in groups:
        sel = [ev for ev in events if lo <= ev[key] < hi]
        if sel:
            out.append(line(comparison, name, sel))
    return out


wgs = [event(*r[:5]) for r in tsv(TRUTH, "OM9_22.truth.tsv")]
origin = {(r[0], r[1], r[2], r[3]): (r[4], r[5]) for r in tsv(bench(LIB, "cnvkit"), "jaccard", "gt_bedified", "bedified.origin.tsv")}
assessable = [event(*r[:5], source=origin[(r[0], r[1], r[2], r[3])]) for r in tsv(bench(LIB, "cnvkit"), "jaccard", "gt_bedified", "bedified.tsv") if not from_array(r)]
array = [event(*r[:5], source=(r[6], r[7]), fraction=float(r[8])) for r in array_events("OM9_22")]
for ev in array:
    ev["length"] = ev["source"][1] - ev["source"][0] + 1
capture = {}
for c, s, e, *_ in tsv(PANELS, PANEL + ".bed"):
    capture.setdefault(c, []).append((int(s) + 1, int(e)))
capture = {c: merged(v) for c, v in capture.items()}

wgs_by_type, array_by_type = by_type(wgs), by_type(array)
for events, other in ((wgs, array_by_type), (assessable, array_by_type), (array, wgs_by_type)):
    for ev in events:
        ev["coverage"] = coverage(other.get((ev["chr"], ev["type"]), []), ev["start"], ev["end"])
        ev["supported"] = ev["coverage"] >= MIN_COVERAGE
for ev in array:
    ev["in_capture"] = any(ev["start"] <= ce and ev["end"] >= cs for cs, ce in capture.get(ev["chr"], []))

first, second = "WGS events supported by array", "Array events supported by WGS"
rows = [line(first, "All events", wgs)] + grouped(first, wgs, LENGTH_GROUPS, "length")
rows.append(line(first, "Assessable on the panel, trimmed to the capture regions", assessable))
rows += [line(second, "All events", array)] + grouped(second, array, LENGTH_GROUPS, "length") + grouped(second, array, FRACTION_GROUPS, "fraction")
rows.append(line(second, "Overlapping a capture region of the panel", [ev for ev in array if ev["in_capture"]]))

header = ["Comparison", "Group", "Events", "Supported", "Supported (%)", "Shortest (kb)", "Median length (kb)"]
with open(out("table_wgs_array.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(header)
    w.writerows(rows)
with open(out("table_wgs_array_events.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["set", "chr", "start", "end", "type", "cn", "source_start", "source_end", "length", "aberrant_cell_fraction_pct", "overlaps_capture_region",
                "coverage_by_other_platform", "supported"])
    for name, events in (("wgs", wgs), ("wgs_assessable_clipped", assessable), ("array", array)):
        for ev in events:
            src = ev["source"] or ("", "")
            w.writerow([name, ev["chr"], ev["start"], ev["end"], ev["type"], ev["cn"], src[0], src[1], ev["length"], "" if ev["fraction"] is None else f"{ev['fraction']:.1f}",
                        {True: "yes", False: "no", None: ""}[ev.get("in_capture")], f"{ev['coverage']:.3f}", "yes" if ev["supported"] else "no"])
for r in rows:
    print(r)
