import csv
import os
from fractions import Fraction

from data import LIBS, PAIRS, TOOLS, bench, capture_targets, out, tsv

PANEL = "V1"
GENES = {"IKZF1": "IKZF1", "CDKN2A": "CDKN2A", "CDKN2B-AS1": "CDKN2B", "BTG1": "BTG1", "RB1": "RB1"}
ORDER = [tool for tool, _ in TOOLS]
MARK = "✓"

names = dict(TOOLS)
targets = capture_targets(PANEL)


def f1(r):
    tp, fn, fp = int(r["TP"]), int(r["FN"]), int(r["FP"])
    return Fraction(2 * tp, 2 * tp + fn + fp) if tp else Fraction(0)


with open(os.path.join(PAIRS, "metrics_pooled_by_pair.csv"), encoding="utf-8", newline="") as fh:
    pooled = [r for r in csv.DictReader(fh) if r["type"] == "all"]
PAIR = min(pooled, key=lambda r: (-f1(r), *[names[t] for t in r["tool"].split("+")]))["tool"]
PAIR_NAME = " + ".join(names[t] for t in PAIR.split("+"))


def gene_label(found):
    genes = [GENES[n] for n in GENES if n in found]
    if "CDKN2A" in genes and "CDKN2B" in genes:
        genes = [g for g in genes if g not in ("CDKN2A", "CDKN2B")] + ["CDKN2A/B"]
    return ", ".join(genes)


def size(n):
    return f"{n / 10 ** 6:.1f} Mb" if n >= 10 ** 6 else f"{n / 1000:.1f} kb"


rows, totals = [], {t: 0 for t in ORDER + [PAIR]}
for lib, name, _ in LIBS:
    origin = tsv(bench(lib, "cnvkit"), "jaccard", "gt_bedified", "bedified.origin.tsv")
    missed = {}
    for tool, folder in [(t, bench(lib, t)) for t in ORDER] + [(PAIR, os.path.join(PAIRS, PAIR, lib))]:
        fn = tsv(folder, "jaccard", "eval_overlap", "fn.tsv")
        for r in fn:
            k = int(r[0][1:]) - 1
            assert tuple(origin[k][:4]) == (r[1], r[2], r[3], r[4]), (lib, tool, r)
        missed[tool] = {r[0] for r in fn}
    for k, (c, s, e, kind, raw_s, raw_e, cn, *_) in enumerate(origin):
        s, e = int(s), int(e)
        hit = [(ts, te, n) for ts, te, n in targets.get(c, []) if ts <= e and te >= s]
        found = {n for _, _, n in hit} & set(GENES)
        if not found:
            continue
        tid = f"T{k + 1:05d}"
        detected = [tool for tool in ORDER if tid not in missed[tool]]
        pair = tid not in missed[PAIR]
        for tool in detected + [PAIR] * pair:
            totals[tool] += 1
        rows.append([name, gene_label(found), f"{c}:{int(raw_s):,}–{int(raw_e):,}", cn, size(int(raw_e) - int(raw_s) + 1), len(hit)]
                    + [MARK if tool in detected else "" for tool in ORDER] + [len(detected), MARK if pair else ""])
rows.append(["Events detected", "", "", "", "", ""] + [totals[t] for t in ORDER] + ["", totals[PAIR]])

with open(out("table_goi_detection.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["Cell line", "Gene", "Region", "Copy number (WGS)", "Size", "Targets"] + [names[t] for t in ORDER] + ["Callers", PAIR_NAME])
    w.writerows(rows)
for r in rows:
    print(r)
