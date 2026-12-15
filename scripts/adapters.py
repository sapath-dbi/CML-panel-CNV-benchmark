import glob
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PANELS = os.path.join(ROOT, "truth", "panels")
PAR = {"chrX": [(10001, 2781479), (155701383, 156030895)], "chrY": [(10001, 2781479), (56887903, 57217415)]}
DONOR_SEX = {"BV173_V1": "XY", "K562_V1": "XX", "KCL22_V1": "XX", "OM9_22_V1": "XX"}
COLUMNS = ("library", "chrom", "start", "end", "type")


def expected(chrom, sex, par=False):
    if chrom == "chrY":
        return 1 if sex == "XY" and not par else 0
    if chrom == "chrX":
        return 1 if sex == "XY" and not par else 2
    return 2


def norm(c):
    return c if c.startswith("chr") else "chr" + c


def state(chrom, cn, sex, par=False):
    e = expected(chrom, sex, par)
    return None if cn == e else ("loss" if cn < e else "gain")


def bed_regions(path):
    found = {}
    for line in open(path, encoding="utf-8"):
        if line.strip():
            c, s, e = line.split("\t")[:3]
            found.setdefault(c, []).append((int(s) + 1, int(e)))
    out = {}
    for c, v in found.items():
        m = []
        for s, e in sorted(v):
            if m and s <= m[-1][1]:
                m[-1][1] = max(m[-1][1], e)
            else:
                m.append([s, e])
        out[c] = m
    return out


def capture(library):
    return bed_regions(os.path.join(PANELS, library.rsplit("_", 1)[1] + ".bed"))


def pieces(chrom, s, e, sex, regions):
    cuts, pos = [], s
    for ps, pe in PAR.get(chrom, []):
        if pe < pos or ps > e:
            continue
        if ps > pos:
            cuts.append((pos, ps - 1, False))
        cuts.append((max(pos, ps), min(e, pe), True))
        pos = min(e, pe) + 1
    if pos <= e:
        cuts.append((pos, e, False))
    if len({expected(chrom, sex, par) for _, _, par in cuts}) == 1:
        return [(s, e, cuts[0][2])]
    out = []
    for a, b, par in cuts:
        hit = [(max(a, ts), min(b, te)) for ts, te in regions.get(chrom, []) if ts <= b and te >= a]
        if hit:
            out.append((min(h[0] for h in hit), max(h[1] for h in hit), par))
    return out


def one(folder, pattern):
    hits = glob.glob(os.path.join(folder, pattern))
    if len(hits) != 1:
        sys.exit("expected one file for %s in %s, found %d" % (pattern, folder, len(hits)))
    return hits[0]


def event_table(raw, library):
    for line in open(one(raw, "events_%s.tsv" % library), encoding="utf-8"):
        if line.strip():
            c = line.rstrip("\n").split("\t")
            yield c[0], int(c[1]), int(c[2]), c[3]


def convert(events):
    raw, library, out = sys.argv[1:4]
    rows = list(events(raw, library))
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w", newline="\n", encoding="ascii") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        for chrom, start, end, kind in rows:
            fh.write("%s\t%s\t%d\t%d\t%s\n" % (library, chrom, start, end, kind))
