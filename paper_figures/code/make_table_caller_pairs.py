import csv
import os
from fractions import Fraction

from data import PAIRS, ROOT, TOOLS, out

LABEL = dict(TOOLS)
TYPES = ("all", "gain", "loss")


def read(path):
    with open(path, encoding="utf-8", newline="") as fh:
        return {(r["tool"], r["type"]): r for r in csv.DictReader(fh)}


def f1(r):
    tp, fn, fp = int(r["TP"]), int(r["FN"]), int(r["FP"])
    return Fraction(2 * tp, 2 * tp + fn + fp) if tp else Fraction(0)


single = read(os.path.join(ROOT, "metrics_pooled_by_tool.csv"))
pairs = read(os.path.join(PAIRS, "metrics_pooled_by_pair.csv"))
rows, summary = [], []
for kind in TYPES:
    best = max(f1(single[(t, kind)]) for t, _ in TOOLS)
    block = []
    for (pair, t), r in pairs.items():
        if t != kind:
            continue
        a, b = pair.split("+")
        fa, fb = f1(single[(a, kind)]), f1(single[(b, kind)])
        block.append([LABEL[a], LABEL[b], kind, r["TP"], r["FN"], r["FP"], r["precision"], r["recall"], r["f1"], single[(a, kind)]["f1"], single[(b, kind)]["f1"],
                      "yes" if f1(r) > max(fa, fb) else "no", "yes" if f1(r) > best else "no"])
    block.sort(key=lambda x: (-f1(dict(TP=x[3], FN=x[4], FP=x[5])), x[0], x[1]))
    rows += block
    name = {"all": "gains and losses", "gain": "gains", "loss": "losses"}[kind]
    summary += [[name, "Highest F1 of a single caller", f"{float(best):.4f}"], [name, "Pairs of callers", len(block)],
                [name, "Pairs without calls", sum(x[6] == "NA" for x in block)],
                [name, "Pairs with an F1 above both callers alone", sum(x[11] == "yes" for x in block)],
                [name, "Pairs with an F1 above the best single caller", sum(x[12] == "yes" for x in block)],
                [name, "Highest F1 of a pair", block[0][8]], [name, "Pair with the highest F1", f"{block[0][0]} + {block[0][1]}"]]


def write(name, header, data):
    with open(out(name), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(data)


write("table_caller_pairs.csv", ["Caller 1", "Caller 2", "Type", "TP", "FN", "FP", "Precision", "Recall", "F1", "F1 of caller 1 alone", "F1 of caller 2 alone",
                                 "F1 above both callers alone", "F1 above the best single caller"], rows)
write("table_caller_pairs_summary.csv", ["Type", "Quantity", "Value"], summary)
for r in summary:
    print(r)
