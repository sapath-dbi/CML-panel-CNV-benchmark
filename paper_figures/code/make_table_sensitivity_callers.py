import csv
import os

from data import LIBS, ROOT, SENSITIVITY, SHORT, out

OVERALL = "All four cell lines"
RUNS = [("CODEX2", "codex2", "main analysis (K = 3, chosen by BIC)", ROOT),
        ("CODEX2", "codex2", "two latent factors (K = 2)", os.path.join(SENSITIVITY, "codex2_V1_K2")),
        ("CNV-Z", "cnv_z", "main analysis (default filter)", ROOT),
        ("CNV-Z", "cnv_z", "leave-one-out background", os.path.join(SENSITIVITY, "cnvz_V1_loo"))]


def metrics(folder, tool):
    with open(os.path.join(folder, "metrics_by_tool_library.csv"), encoding="utf-8") as fh:
        by_library = {r["library"]: r for r in csv.DictReader(fh) if r["tool"] == tool and r["type"] == "all"}
    with open(os.path.join(folder, "metrics_pooled_by_tool.csv"), encoding="utf-8") as fh:
        pooled = next(r for r in csv.DictReader(fh) if r["tool"] == tool and r["type"] == "all")
    return by_library, pooled


def ratios(tp, fn, fp):
    precision = f"{tp / (tp + fp):.4f}" if tp + fp else "NA"
    return precision, f"{tp / (tp + fn):.4f}", f"{2 * tp / (2 * tp + fp + fn):.4f}"


rows = []
for caller, tool, analysis, folder in RUNS:
    by_library, pooled = metrics(folder, tool)
    for lib, _, _ in LIBS:
        tp, fn, fp = (int(by_library[lib][k]) for k in ("TP", "FN", "FP"))
        rows.append([caller, analysis, SHORT[lib], tp, fn, fp, *ratios(tp, fn, fp)])
    rows.append([caller, analysis, OVERALL] + [pooled[k] for k in ("TP", "FN", "FP", "precision", "recall", "f1")])
with open(out("table_sensitivity_callers.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["Caller", "Analysis", "Cell line", "TP", "FN", "FP", "Precision", "Recall", "F1"])
    w.writerows(rows)
