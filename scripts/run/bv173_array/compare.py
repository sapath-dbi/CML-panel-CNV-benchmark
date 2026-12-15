import csv
import os
import statistics
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
from data import PANELS, SENSITIVITY, TRUTH, bench, capture_targets, clip_to_capture, coverage, merged, truth_stats, tsv

LIB, PANEL, LINE = "BV173_V1", "V1", "BV173"
OUT = os.path.join(SENSITIVITY, "bv173_array")
MIN_COVERAGE = 0.5
LENGTH_GROUPS = [("Shorter than 10 kb", 0, 10 ** 4), ("10 kb to <100 kb", 10 ** 4, 10 ** 5), ("100 kb to <1 Mb", 10 ** 5, 10 ** 6), ("1 Mb or longer", 10 ** 6, 10 ** 12)]
FRACTION_GROUPS = [("Aberrant cell fraction 70% or higher", 70, 101), ("Aberrant cell fraction 30% to <70%", 30, 70), ("Aberrant cell fraction below 30%", 0, 30)]
TABLE1_GROUPS = [("<1 kb", 0, 10 ** 3), ("1–10 kb", 10 ** 3, 10 ** 4), ("10–100 kb", 10 ** 4, 10 ** 5), ("100 kb–1 Mb", 10 ** 5, 10 ** 6), ("≥1 Mb", 10 ** 6, 10 ** 12)]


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


def table1_row(section, platform, kinds, lengths, total=None):
    bins = [sum(lo <= x < hi for x in lengths) for _, lo, hi in TABLE1_GROUPS]
    assert set(kinds) <= {"gain", "loss"} and sum(bins) == len(kinds) == len(lengths)
    return [section, LINE, PANEL if section != "Genome-wide" else "", platform, len(kinds), f"{100 * len(kinds) / total:.1f}" if total else "", kinds.count("gain"), kinds.count("loss"), *bins]


def write(name, header, rows):
    with open(os.path.join(OUT, name), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(rows)


raw_array = tsv(TRUTH, "BV173.array.tsv")
wgs = [event(*r[:5]) for r in tsv(TRUTH, "BV173.truth.tsv")]
origin = {(r[0], r[1], r[2], r[3]): (r[4], r[5]) for r in tsv(bench(LIB, "cnvkit"), "jaccard", "gt_bedified", "bedified.origin.tsv")}
assessable = [event(*r[:5], source=origin[(r[0], r[1], r[2], r[3])]) for r in tsv(bench(LIB, "cnvkit"), "jaccard", "gt_bedified", "bedified.tsv")]
array = [event(*r[:5], source=(r[6], r[7]), fraction=float(r[8])) for r in raw_array]
for ev, r in zip(array, raw_array):
    ev["length"] = ev["source"][1] - ev["source"][0] + 1
    ev.update(nexus=r[9], estimated_cn=r[10], probes=int(r[11]), mosaic=r[12])
capture = {}
for c, s, e, *_ in tsv(PANELS, PANEL + ".bed"):
    capture.setdefault(c, []).append((int(s) + 1, int(e)))
capture = {c: merged(v) for c, v in capture.items()}
targets = capture_targets(PANEL)

wgs_by_type, array_by_type = by_type(wgs), by_type(array)
for events, other in ((wgs, array_by_type), (assessable, array_by_type), (array, wgs_by_type)):
    for ev in events:
        ev["coverage"] = coverage(other.get((ev["chr"], ev["type"]), []), ev["start"], ev["end"])
        ev["supported"] = ev["coverage"] >= MIN_COVERAGE
for ev in array:
    ev["in_capture"] = any(ev["start"] <= ce and ev["end"] >= cs for cs, ce in capture.get(ev["chr"], []))
    ev["span_shift"] = abs((ev["end"] - ev["start"] + 1) - ev["length"]) / ev["length"] > 0.05

first, second = "WGS events supported by array", "Array events supported by WGS"
rows = [line(first, "All events", wgs)] + grouped(first, wgs, LENGTH_GROUPS, "length")
rows.append(line(first, "Assessable on panel V1, clipped to the capture space", assessable))
rows += [line(second, "All events", array)] + grouped(second, array, LENGTH_GROUPS, "length") + grouped(second, array, FRACTION_GROUPS, "fraction")
rows.append(line(second, "Overlapping a capture region of panel V1", [ev for ev in array if ev["in_capture"]]))
write("table_wgs_array.csv", ["Comparison", "Group", "Events", "Supported", "Supported (%)", "Shortest (kb)", "Median length (kb)"], rows)

events_rows = []
for name, events in (("wgs", wgs), ("wgs_assessable_clipped", assessable), ("array", array)):
    for ev in events:
        src = ev["source"] or ("", "")
        events_rows.append([name, ev["chr"], ev["start"], ev["end"], ev["type"], ev["cn"], src[0], src[1], ev["length"], "" if ev["fraction"] is None else f"{ev['fraction']:.1f}",
                            {True: "yes", False: "no", None: ""}[ev.get("in_capture")], f"{ev['coverage']:.3f}", "yes" if ev["supported"] else "no"])
write("table_wgs_array_events.csv", ["set", "chr", "start", "end", "type", "cn", "source_start", "source_end", "length", "aberrant_cell_fraction_pct", "overlaps_capture_region",
                                     "coverage_by_other_platform", "supported"], events_rows)

s = truth_stats(LIB, PANEL)
assert s["wgs_events"] == len(wgs)
clipped = [(ev, clip_to_capture(ev["chr"], ev["start"], ev["end"], targets)) for ev in array]
clipped = [(ev, hit) for ev, hit in clipped if hit]
assert len({(ev["chr"], ev["type"], hit) for ev, hit in clipped}) == len(clipped)
truth_rows = [table1_row("Genome-wide", "WGS", [ev["type"] for ev in wgs], [ev["length"] for ev in wgs]),
              table1_row("Genome-wide", "SNP array", [ev["type"] for ev in array], [ev["length"] for ev in array]),
              table1_row("Within the capture regions", "WGS", [e[3] for e in s["events"]], s["lengths"], len(wgs)),
              table1_row("Within the capture regions", "SNP array", [ev["type"] for ev, _ in clipped], [hit[1] - hit[0] + 1 for _, hit in clipped], len(array))]
write("table_truth_rows.csv", ["Section", "Cell line", "Panel", "Platform", "Events", "Share of genome-wide events (%)", "Gains", "Losses"] + [n for n, _, _ in TABLE1_GROUPS], truth_rows)


def genes(c, a, b):
    out = []
    for ts, te, name in targets.get(c, []):
        if ts <= b and te >= a and name not in out:
            out.append(name)
    return ", ".join(out)


capture_rows = []
for ev in assessable:
    capture_rows.append(["WGS", ev["chr"], ev["start"], ev["end"], ev["type"], ev["cn"], "", "", ev["source"][0], ev["source"][1], ev["length"], "", "", "",
                         f"{ev['coverage']:.3f}", "yes" if ev["supported"] else "no", genes(ev["chr"], ev["start"], ev["end"])])
for ev, hit in clipped:
    capture_rows.append(["Array", ev["chr"], hit[0], hit[1], ev["type"], ev["cn"], ev["nexus"], ev["estimated_cn"], ev["start"], ev["end"], ev["length"], ev["probes"],
                         f"{ev['fraction']:.1f}", ev["mosaic"], f"{ev['coverage']:.3f}", "yes" if ev["supported"] else "no", genes(ev["chr"], ev["start"], ev["end"])])
write("capture_events.csv", ["platform", "chr", "clipped_start", "clipped_end", "type", "cn", "array_event", "array_estimated_cn", "start", "end", "length", "array_probes",
                             "aberrant_cell_fraction_pct", "mosaic", "coverage_by_other_platform", "supported", "capture_genes"], capture_rows)

probes = sorted(ev["probes"] for ev in array)
lengths = sorted(ev["length"] for ev in array)
summary = [("array gain/loss rows mapped to GRCh38", len(array)),
           ("array gains", sum(ev["type"] == "gain" for ev in array)),
           ("array losses", sum(ev["type"] == "loss" for ev in array)),
           ("array losses by report type", "; ".join(f"{k} {sum(ev['nexus'] == k for ev in array)}" for k in ("Loss", "Hemizygous Loss", "Homozygous Loss"))),
           ("array events reported as mosaic", sum(ev["mosaic"] == "Yes" for ev in array)),
           ("array events shorter than 10 kb", sum(l < 10 ** 4 for l in lengths)),
           ("shortest array event (bp, report length)", lengths[0]),
           ("median array event length (bp)", statistics.median(lengths)),
           ("fewest probes in an array event", probes[0]),
           ("median probes per array event", statistics.median(probes)),
           ("most probes in an array event", probes[-1]),
           ("array events with 10 or fewer probes", sum(p <= 10 for p in probes)),
           ("probes of the shortest array event", min(array, key=lambda ev: ev["length"])["probes"]),
           ("length of the array event with fewest probes (bp)", min(array, key=lambda ev: ev["probes"])["length"]),
           ("reported length per probe within events, median (bp)", round(statistics.median(ev["length"] / ev["probes"] for ev in array))),
           ("reported length per probe within events, range (bp)", f"{min(ev['length'] / ev['probes'] for ev in array):.0f}-{max(ev['length'] / ev['probes'] for ev in array):.0f}"),
           ("array events with GRCh38 span more than 5% off the reported length", sum(ev["span_shift"] for ev in array)),
           ("of those, overlapping a capture region", sum(ev["span_shift"] and ev["in_capture"] for ev in array)),
           ("array events overlapping a capture region", len(clipped)),
           ("WGS truth events", len(wgs)),
           ("WGS events assessable on panel V1", len(assessable))]
write("summary.csv", ["item", "value"], summary)
for r in rows + truth_rows + summary:
    print(r)
