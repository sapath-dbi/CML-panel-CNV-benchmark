import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import simlib as L

design_dir, stats_path = sys.argv[1], sys.argv[2]
targets = [L.Targets(os.path.join(design_dir, d + ".bed")) for d in L.DESIGNS]
hap = {}
if len(sys.argv) > 3:
    with open(sys.argv[3]) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split()
            if len(f) >= 3 and f[1] in ("H1", "H2"):
                hap[f[0]] = (f[1][1], f[2])
n = dict.fromkeys(["pairs_seen", "single_mate", "more_than_two_records", "different_chromosome", "same_strand",
                   "fragment_length_out_of_range", "no_target_overlap", "kept", "kept_in_deletion_interval",
                   "kept_in_interval_with_haplotype"], 0)
per_design = [0, 0, 0, 0]
out = sys.stdout


def flush(group):
    n["pairs_seen"] += 1
    if len(group) == 1:
        n["single_mate"] += 1
        return
    if len(group) != 2:
        n["more_than_two_records"] += 1
        return
    a, b = group
    if a[2] != b[2] or a[6] != "=":
        n["different_chromosome"] += 1
        return
    if (int(a[1]) & 16) == (int(b[1]) & 16):
        n["same_strand"] += 1
        return
    tlen = abs(int(a[8]))
    if not 0 < tlen <= L.MAX_FRAGMENT:
        n["fragment_length_out_of_range"] += 1
        return
    s = min(int(a[3]), int(b[3])) - 1
    e = s + tlen
    mask = 0
    for i, t in enumerate(targets):
        if t.overlaps(a[2], s, e):
            mask |= 1 << i
    if not mask:
        n["no_target_overlap"] += 1
        return
    n["kept"] += 1
    for i in range(4):
        if mask >> i & 1:
            per_design[i] += 1
    extra = ["XD:i:%d" % mask]
    mid = (s + e) // 2
    if a[2] == L.DEL[0] and L.DEL[1] <= mid < L.DEL[2]:
        n["kept_in_deletion_interval"] += 1
        extra.append("XI:i:1")
        h = hap.get(a[0])
        if h:
            n["kept_in_interval_with_haplotype"] += 1
            extra += ["XH:i:" + h[0], "XP:i:" + h[1]]
    for r in group:
        out.write("\t".join(r + extra) + "\n")


group, name = [], None
for line in sys.stdin:
    if line[0] == "@":
        out.write(line)
        continue
    f = line.rstrip("\n").split("\t")
    if f[0] != name:
        if group:
            flush(group)
        group, name = [], f[0]
    group.append(f)
if group:
    flush(group)
with open(stats_path, "w") as fh:
    for k, v in n.items():
        fh.write("%s\t%d\n" % (k, v))
    for d, v in zip(L.DESIGNS, per_design):
        fh.write("kept_pairs_overlapping_design_%s\t%d\n" % (d, v))
