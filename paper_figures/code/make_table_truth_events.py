import collections
import csv

from data import GENE_LABEL, LIBS, assessable_truth, capture_targets, from_array, out, scoring_truth, truth_platforms, tsv

T = capture_targets("V1")
HEADER = ["Cell line", "Position (GRCh38)", "Size (kb)", "Size class", "Type", "Panel genes within the event", "Probes (n)", "Detected by WGS", "Confirmed by SNP array"]


def order(chrom):
    return int(chrom[3:]) if chrom[3:].isdigit() else {"X": 23, "Y": 24}[chrom[3:]]


rows = []
for lib, label, _ in LIBS:
    name = lib.rsplit("_", 1)[0]
    raw = [r for r in tsv(scoring_truth(name)) if not from_array(r)]
    plat = truth_platforms(lib)
    assert len(plat) == len(assessable_truth(lib))
    for e, p in sorted(plat, key=lambda x: (order(x[0][0]), int(x[0][1]))):
        assert not from_array(e) and p in ("both", "WGS", "WGS only")
        par = [r for r in raw if r[0] == e[0] and r[3] == e[3] and int(r[1]) <= int(e[1]) and int(r[2]) >= int(e[2])]
        assert len(par) == 1
        s, t = int(par[0][1]), int(par[0][2])
        genes = []
        for a, b, g in T[e[0]]:
            g = GENE_LABEL.get(g, g)
            if a <= int(e[2]) and b >= int(e[1]) and g not in genes:
                genes.append(g)
        assert genes
        targets = sum(1 for a, b, _ in T[e[0]] if a <= int(e[2]) and b >= int(e[1]))
        array = ("Yes" if p == "both" else "No") if name in ("BV173", "OM9_22") else "No array data"
        n = t - s + 1
        cls = "10–100 kb" if 10 ** 4 <= n < 10 ** 5 else "100 kb–1 Mb" if 10 ** 5 <= n < 10 ** 6 else "≥1 Mb" if n >= 10 ** 6 else None
        assert cls
        rows.append([label, "%s:%s–%s" % (e[0], format(s, ","), format(t, ",")), format(n / 1e3, ",.1f"), cls, e[3].capitalize(), ", ".join(genes), targets, "Yes", array])

with open(out("table_truth_events.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(HEADER)
    w.writerows(rows)
print(len(rows), sorted(collections.Counter((r[0], r[4]) for r in rows).items()), sorted(collections.Counter((r[0], r[8]) for r in rows).items()))
