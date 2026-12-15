import bisect
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sim4lib as L

seed, thin, purity = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]) / 100.0
stats_path = sys.argv[4]
ND = len(L.DESIGNS)
outs = [open(p, "w") for p in sys.argv[5:5 + ND]]
loss = {}
if len(sys.argv) > 5 + ND:
    for line in open(sys.argv[5 + ND]):
        if line.startswith("#") or not line.strip():
            continue
        c, s, e, k = line.split()[:4]
        loss.setdefault(c, []).append((int(s), int(e), float(k)))
    for c in loss:
        loss[c].sort()
loss_starts = {c: [x[0] for x in v] for c, v in loss.items()}
n = dict.fromkeys(["records_in", "records_thinned_out", "segment1_records_after_thinning", "segment1_records_removed",
                   "segment2_records_after_thinning", "segment2_records_removed",
                   "loss_map_records_seen", "loss_map_records_removed"], 0)
written = [0] * len(outs)


def keep_fraction(c, mid):
    st = loss_starts.get(c)
    if not st:
        return None
    i = bisect.bisect_right(st, mid) - 1
    if i >= 0 and loss[c][i][1] > mid:
        return loss[c][i][2]
    return None


for line in sys.stdin:
    if line[0] == "@":
        for o in outs:
            o.write(line)
        continue
    n["records_in"] += 1
    f = line.rstrip("\n").split("\t")
    name = f[0]
    if seed != "none" and L.uniform(seed, "thin", name) >= thin:
        n["records_thinned_out"] += 1
        continue
    mask, seg = 0, 0
    for x in f[11:]:
        if x.startswith("XD:i:"):
            mask = int(x[5:])
        elif x.startswith("ZG:i:"):
            seg = int(x[5:])
    if seg:
        n["segment%d_records_after_thinning" % seg] += 1
        if seed != "none" and purity > 0:
            u = L.uniform(seed, "del", name)
            if u < (purity / 2 if seg == 1 else purity):
                n["segment%d_records_removed" % seg] += 1
                continue
    if loss:
        mid = min(int(f[3]), int(f[7])) - 1 + abs(int(f[8])) // 2
        k = keep_fraction(f[2], mid)
        if k is not None:
            n["loss_map_records_seen"] += 1
            if L.uniform(seed, "mock", name) >= k:
                n["loss_map_records_removed"] += 1
                continue
    for i in range(len(outs)):
        if mask >> i & 1:
            outs[i].write(line)
            written[i] += 1
for o in outs:
    o.close()
with open(stats_path, "w") as fh:
    fh.write("seed\t%s\nthin_fraction\t%s\ntumour_fraction\t%s\nloss_map\t%s\n" % (seed, thin, purity, sys.argv[5 + ND] if len(sys.argv) > 5 + ND else ""))
    for k, v in n.items():
        fh.write("%s\t%d\n" % (k, v))
    for d, v in zip(L.DESIGNS, written):
        fh.write("records_written_%s\t%d\n" % (d, v))
