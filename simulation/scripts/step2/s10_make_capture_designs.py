import bisect
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import common as C

OUT = os.path.join(C.DESIGN, "step2")
RES = os.path.join(C.RESULTS, "step2")
os.makedirs(OUT, exist_ok=True)
os.makedirs(RES, exist_ok=True)
PROBE_BEFORE, PROBE_AFTER = 59, 60
PAD = 1000
sizes = {}
with open(os.path.join(C.INPUTS, "custom", "GRCh38.chrom.sizes")) as fh:
    for line in fh:
        c, n = line.split()
        sizes[c] = int(n)

custom = []
with open(os.path.join(C.INPUTS, "custom", "V1.bed")) as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        custom.append((f[0], int(f[1]), int(f[2]), f[3]))
by = {}
for c, s, e, _ in custom:
    by.setdefault(c, []).append((s, e))
for c in by:
    by[c].sort()
cstarts = {c: [x[0] for x in v] for c, v in by.items()}
cmaxlen = max(e - s for _, s, e, _ in custom)


def hits_custom(c, s, e):
    v = by.get(c)
    if not v:
        return False
    i = bisect.bisect_left(cstarts[c], s - cmaxlen)
    while i < len(v) and v[i][0] < e:
        if v[i][1] > s:
            return True
        i += 1
    return False


def write(name, rows):
    rows = sorted(rows, key=lambda r: (r[0], r[1], r[2]))
    with open(os.path.join(OUT, name), "w", encoding="ascii", newline="\n") as fh:
        for r in rows:
            fh.write("%s\t%d\t%d\t%s\n" % r)
    return rows


summary = [("V1", len(custom), 0, 0, 0, 0, 0, len(custom), sum(e - s for _, s, e, _ in custom))]
write("V1.bed", custom)
union = [(c, s, e) for c, s, e, _ in custom]
for tag, fname in C.BACKBONES:
    markers = set()
    n_rows = 0
    with open(os.path.join(C.INPUTS, "twist", fname)) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            n_rows += 1
            markers.add((f[0], int(f[1]), f[3]))
    pos = {}
    for c, s, label in markers:
        pos.setdefault((c, s), []).append(label)
    probes, dropped = [], 0
    for (c, s), labels in pos.items():
        a, b = max(0, s - PROBE_BEFORE), min(sizes[c], s + 1 + PROBE_AFTER)
        if hits_custom(c, a, b):
            dropped += 1
            continue
        probes.append((c, a, b, sorted(labels)[0]))
    probes.sort()
    merged, n_joined = [], 0
    for p in probes:
        if merged and merged[-1][0] == p[0] and p[1] < merged[-1][2]:
            m = merged[-1]
            merged[-1] = (m[0], m[1], max(m[2], p[2]), m[3])
            n_joined += 1
        else:
            merged.append(p)
    bb = [(c, s, e, "BB_" + label) for c, s, e, label in merged]
    write("V1_Twist%s.bed" % tag, custom + bb)
    summary.append(("V1_Twist%s" % tag, len(custom), n_rows, len(pos), dropped, n_joined, len(bb), len(custom) + len(bb),
                    sum(e - s for _, s, e, _ in custom + bb)))
    if tag == "25kb":
        union += [(c, s, e) for c, s, e, _ in bb]
    else:
        big = set()
        with open(os.path.join(OUT, "V1_Twist25kb.bed")) as fh:
            for line in fh:
                f = line.split("\t")
                big.add((f[0], int(f[1]), int(f[2])))
        union += [(c, s, e) for c, s, e, _ in bb if (c, s, e) not in big]

union.sort()
pad = []
for c, s, e in union:
    a, b = max(0, s - PAD), min(sizes[c], e + PAD)
    if pad and pad[-1][0] == c and a <= pad[-1][2]:
        pad[-1] = (c, pad[-1][1], max(pad[-1][2], b))
    else:
        pad.append((c, a, b))
with open(os.path.join(OUT, "union_padded%d.bed" % PAD), "w", encoding="ascii", newline="\n") as fh:
    for r in pad:
        fh.write("%s\t%d\t%d\n" % r)
with open(os.path.join(RES, "capture_designs.tsv"), "w", encoding="ascii", newline="\n") as fh:
    fh.write("design\tcustom_regions\tbackbone_rows_in_file\tbackbone_positions\tprobes_left_out_overlap_custom\t"
             "probes_joined_to_a_neighbour\tbackbone_targets\ttargets_total\tbases_total\n")
    for r in summary:
        fh.write("\t".join(str(x) for x in r) + "\n")
    fh.write("#probe: %d bases before the marker, the marker, %d bases after it (120 bp)\n" % (PROBE_BEFORE, PROBE_AFTER))
    fh.write("#union_padded%d.bed: %d regions, %d bases\n" % (PAD, len(pad), sum(b - a for _, a, b in pad)))
print(open(os.path.join(RES, "capture_designs.tsv")).read())
