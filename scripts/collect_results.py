import csv
import os
import re
from collections import Counter

import openpyxl
from openpyxl.styles import Font
from openpyxl.utils import get_column_letter

from data import CALLERS, DERIVED, LIBS, WORK, bench

OUT = os.path.join(DERIVED, "RESULTS.xlsx")
FIELDS = [
    ("truth_events", r"truth events\s*:\s*(\d+)"),
    ("calls_scored", r"input events\s*:\s*(\d+)"),
    ("calls_submitted", r"calls submitted\s*:\s*(\d+)"),
    ("calls_matching_truth", r"TP \(input-side\)\s*:\s*(\d+)"),
    ("FP", r"FP \(input-side\)\s*:\s*(\d+)"),
    ("FN", r"FN \(truth-side\)\s*:\s*(\d+)"),
]
TYPES = ("all", "gain", "loss")


def num(v):
    if v is None or v == "NA":
        return v
    return float(v) if "." in v else int(v)


def parse(path):
    txt = open(path, encoding="utf-8").read()
    out = {}
    for name, pat in FIELDS:
        m = re.search(pat, txt)
        out[name] = num(m.group(1)) if m else None
    return out


def runs():
    for lib, _, _ in LIBS:
        for tool in sorted(t for t, *_ in CALLERS):
            yield lib, tool, bench(lib, tool)


def summary(d, sub, kind):
    return os.path.join(d, sub, "eval_overlap", "summary.overlap.txt") if kind == "all" else os.path.join(d, sub, "by_type", kind, "eval_overlap", "summary.overlap.txt")


def metrics(found, sub="jaccard"):
    rows = []
    for lib, tool, d in found:
        for kind in TYPES:
            v = parse(summary(d, sub, kind))
            assert v["FP"] == v["calls_scored"] - v["calls_matching_truth"], (lib, tool, kind)
            rows.append(dict(library=lib, tool=tool, type=kind, assessable_truth_events=v["truth_events"], TP=v["truth_events"] - v["FN"], FN=v["FN"],
                             calls=v["calls_scored"], FP=v["FP"]))
    return rows


def score(tp, fn, fp):
    precision = tp / (tp + fp) if tp + fp else None
    recall = tp / (tp + fn)
    f1 = 2 * precision * recall / (precision + recall) if precision is not None and precision + recall else 0.0
    return precision, recall, f1


def pooled(rows):
    out = []
    for tool in dict.fromkeys(r["tool"] for r in rows):
        for kind in TYPES:
            sel = [r for r in rows if r["tool"] == tool and r["type"] == kind]
            tp, fn, fp = (sum(r[k] for r in sel) for k in ("TP", "FN", "FP"))
            precision, recall, f1 = score(tp, fn, fp)
            out.append(dict(tool=tool, type=kind, TP=tp, FN=fn, FP=fp, precision=precision, recall=recall, f1=f1))
    return out


def write_csv(path, rows):
    fmt = lambda v: "NA" if v in (None, "NA") else (f"{v:.4f}" if isinstance(v, float) else v)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, rows[0].keys())
        w.writeheader()
        w.writerows({k: fmt(v) for k, v in r.items()} for r in rows)


def write_metrics(folder, found, sub="jaccard", names=("metrics_by_tool_library.csv", "metrics_pooled_by_tool.csv")):
    rows = metrics(found, sub)
    write_csv(os.path.join(folder, names[0]), rows)
    write_csv(os.path.join(folder, names[1]), pooled(rows))
    return rows, pooled(rows)


def sheet(wb, name, rows):
    ws = wb.create_sheet(name)
    ws.append(list(rows[0].keys()))
    for r in rows:
        ws.append(["NA" if v is None else (round(v, 4) if isinstance(v, float) else v) for v in r.values()])


def main():
    found = list(runs())
    by_library, pooled_rows = write_metrics(DERIVED, found)
    submitted = {(lib, tool): parse(summary(d, "jaccard", "all"))["calls_submitted"] for lib, tool, d in found}
    for r in by_library:
        r["calls_submitted"] = submitted[(r["library"], r["tool"])] if r["type"] == "all" else None
    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    sheet(wb, "pooled", pooled_rows)
    sheet(wb, "by_library", by_library)
    status = [["jaccard", lib, tool, kind, "scored" if os.path.isfile(summary(d, "jaccard", kind)) else "not_scored",
               os.path.relpath(summary(d, "jaccard", kind), WORK).replace("\\", "/")] for lib, tool, d in found for kind in TYPES]
    sf = wb.create_sheet("file_status")
    sf.append(["scoring", "library", "tool", "type", "status", "summary_path"])
    for r in status:
        sf.append(r)
    for s in wb:
        for c in s[1]:
            c.font = Font(bold=True)
        s.freeze_panes = "A2"
        s.auto_filter.ref = s.dimensions
        for i, c in enumerate(s[1], start=1):
            s.column_dimensions[get_column_letter(i)].width = 60 if c.value == "summary_path" else max(11, len(str(c.value)) + 3)
    wb.save(OUT)
    for k, v in sorted(Counter((r[0], r[4]) for r in status).items()):
        print(k, v)


if __name__ == "__main__":
    main()
