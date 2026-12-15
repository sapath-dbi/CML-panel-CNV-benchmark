import csv
import os

from data import CALLERS, DERIVED, PANELS, TRUTH, WORK, out, raw, tsv

rows = []


def add(number, value, source, locator):
    rows.append([number, value, os.path.relpath(source, WORK).replace("\\", "/"), locator])


def cells(path, keys, prefix, rows_of=None):
    with open(path, encoding="utf-8", newline="") as fh:
        data = list(csv.reader(fh))
    head = data[0]
    for n, r in enumerate(data[1:], start=2):
        if rows_of is not None and r[0] not in rows_of:
            continue
        name = ", ".join(r[i] for i in keys if r[i])
        for i, v in enumerate(r):
            if i not in keys and v != "":
                add(f"{prefix}: {name}: {head[i]}", v, path, f"line {n}, column {head[i]}")


bed = os.path.join(PANELS, "V1.bed")
targets = tsv(bed)
add("Panel V1: target regions", f"{len(targets):,}", bed, "number of lines")
add("Panel V1: captured bases", f"{sum(int(r[2]) - int(r[1]) for r in targets):,}", bed, "sum of end minus start")
for line in ("BV173", "K562", "KCL22", "OM9_22"):
    path = raw(f"{line}_V1", "cnv_z")
    for f in sorted(os.listdir(path)):
        if f.endswith(".res.2.3.csv"):
            add(f"CNV-Z default filter: {line.replace('OM9_22', 'OM9;22')}: calls", sum(1 for _ in open(os.path.join(path, f), encoding="utf-8")) - 1, os.path.join(path, f), "number of lines after the header")
rescued = [r for r in csv.DictReader(open(os.path.join(TRUTH, "highcn_rescue.tsv"), encoding="utf-8"), delimiter="\t") if r["decision"] == "rescue"]
for sample in ("BV173_WGS", "K562_WGS", "KCL22_WGS", "OM9_22_WGS"):
    add(f"WGS truth: {sample}: records kept although they failed only the high-copy-number filter", sum(r["sample"] == sample for r in rescued),
        os.path.join(TRUTH, "highcn_rescue.tsv"), f"rows with sample {sample} and decision rescue")

cells(out("table_truth.csv"), (0, 1), "Truth")
cells(out("table_calls.csv"), (0,), "Calls")
cells(out("table_calls_in_capture.csv"), (0,), "Calls in capture regions")
cells(out("table_goi_detection.csv"), (0, 2), "Truth events at IKZF1, CDKN2A/B, BTG1 and RB1")
cells(out("figure_overall_performance_values.csv"), (0, 1), "Performance, gains and losses together", {label for _, label, _, _ in CALLERS})
cells(out("figure_performance_by_type_values.csv"), (0, 1, 2), "Performance by type")

cells(out("figure_assessable_truth_values.csv"), (0, 1), "Assessable truth")
cells(out("table_wgs_array.csv"), (0, 1), "WGS and array")
shared = out("table_shared_calls.csv")
cells(out("table_shared_calls_groups.csv"), (0,), "Call groups of ClinCNV, DECoN and ExomeDepth")
listed = list(csv.DictReader(open(shared, encoding="utf-8")))
for line in dict.fromkeys(r["Cell line"] for r in listed):
    add(f"Call groups of ClinCNV, DECoN and ExomeDepth: groups with all three callers: {line}", sum(r["Cell line"] == line for r in listed), shared, f"rows with Cell line {line}")
add("Call groups of ClinCNV, DECoN and ExomeDepth: groups with all three callers that match two WGS events", sum("; " in r["WGS events matched"] for r in listed), shared,
    "rows with two entries in column WGS events matched")
cells(out("table_capture_gap.csv"), (0,), "Outside capture")
cells(out("table_capture_gap_array.csv"), (0,), "Outside capture, compared with SNP array events")
cells(out("table_caller_pairs_summary.csv"), (0, 1), "Pairs of callers")
cells(out("table_caller_pairs.csv"), (0, 1, 2), "Pairs of callers, overlaps of a call of each caller")
cells(out("table_batch_shared_events.csv"), (0, 1), "Truth events shared within panel V1")
cells(out("table_match_threshold.csv"), (0,), "Sensitivity, match threshold")
cells(out("table_sensitivity_callers.csv"), (0, 1, 2), "Sensitivity, CODEX2 with two latent factors and CNV-Z with a leave-one-out background")
usage = out("table_usage.csv")
cells(usage, (0,), "Resources, panel V1")
table = list(csv.DictReader(open(usage, encoding="utf-8")))
for column, unit in (("wall_min", "wall time (min)"), ("peak_GiB", "peak memory (GiB)")):
    values = [float(r[column]) for r in table]
    add(f"Resources, panel V1: lowest {unit}", f"{min(values):.1f}", usage, f"minimum of column {column}")
    add(f"Resources, panel V1: highest {unit}", f"{max(values):.1f}", usage, f"maximum of column {column}")

match = out("figure_array_truth_match_values.csv")
loci = list(csv.DictReader(open(match, encoding="utf-8")))
for line in dict.fromkeys(r["Cell line"] for r in loci):
    mine = [r for r in loci if r["Cell line"] == line]
    add(f"SNP array and truth events: {line}: loci without a one-to-one correspondence", sum(r["Panel"] != "" for r in mine), match, f"rows with Cell line {line} and a panel letter")
    add(f"SNP array and truth events: {line}: SNP array events corresponding to a single truth event", sum(r["SNP array events"] == "1" and r["Truth events"] == "1" for r in mine), match,
        f"rows with Cell line {line}, one SNP array event and one truth event")
    add(f"SNP array and truth events: {line}: truth events without a SNP array event", sum(r["SNP array events"] == "0" for r in mine), match, f"rows with Cell line {line} and no SNP array event")
cells(out("table_truth_event_targets_summary.csv"), (0,), "Capture targets per truth event")
cells(out("table_truth_event_detection_groups.csv"), (0,), "Truth events detected, by event group")
events = out("table_truth_events.csv")
truth_rows = list(csv.DictReader(open(events, encoding="utf-8")))
add("Truth events listed one by one: rows", len(truth_rows), events, "number of rows")
for line in dict.fromkeys(r["Cell line"] for r in truth_rows if r["Confirmed by SNP array"] != "No array data"):
    for answer in ("Yes", "No"):
        add(f"Truth events listed one by one: {line}: confirmed by SNP array: {answer}", sum(r["Cell line"] == line and r["Confirmed by SNP array"] == answer for r in truth_rows), events,
            f"rows with Cell line {line} and Confirmed by SNP array {answer}")

with open(os.path.join(DERIVED, "manuscript_numbers.tsv"), "w", encoding="utf-8", newline="\n") as fh:
    fh.write("number\tvalue\tsource_file\tlocator\n")
    for r in rows:
        fh.write("\t".join(str(x) for x in r) + "\n")
print(len(rows), "numbers")
