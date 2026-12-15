import os
import shutil
import sys

proj = sys.argv[1]
out = os.path.join(proj, "design", "step4")
os.makedirs(out, exist_ok=True)
for d in ("V1", "V1_Twist25kb", "V1_Twist50kb", "V1_Twist100kb"):
    shutil.copyfile(os.path.join(proj, "design", "step2", d + ".bed"), os.path.join(out, d + ".bed"))
shutil.copyfile(os.path.join(proj, "design", "step3", "V2.bed"), os.path.join(out, "V2.bed"))
reg = []
for st in ("step2", "step3"):
    for l in open(os.path.join(proj, "design", st, "union_padded1000.bed")):
        c, s, e = l.split()[:3]
        reg.append((c, int(s), int(e)))
reg.sort()
j = []
for c, s, e in reg:
    if j and j[-1][0] == c and s <= j[-1][2]:
        j[-1][2] = max(j[-1][2], e)
    else:
        j.append([c, s, e])
with open(os.path.join(out, "union_padded1000.bed"), "w", newline="\n") as fh:
    for c, s, e in j:
        fh.write("%s\t%d\t%d\n" % (c, s, e))
print("union:", len(j), "regions,", sum(e - s for _, s, e in j), "bases")
for d in ("V1", "V1_Twist25kb", "V1_Twist50kb", "V1_Twist100kb", "V2"):
    print(d, sum(1 for _ in open(os.path.join(out, d + ".bed"))), "targets")
