import csv
import glob
import os

PROJ = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DATA = os.environ.get("SIM_DATA", os.path.expanduser("~"))
RES = os.path.join(PROJ, "results", "step9_cn123")
EVENT = {"cdkn2a": ("chr9", 21861593, 22007658), "ikzf1": ("chr7", 50275254, 50395530)}
PAD = 2_000_000


def rows(path):
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            yield dict(zip(head, line.rstrip("\n").split("\t")))


bins, segs, n = [], [], 0
for r in csv.DictReader(open(os.path.join(RES, "cnvkit_nocen_raw.tsv"), encoding="utf-8"), delimiter="\t"):
    chrom, a, b = EVENT[r["locus"]]
    lo, hi = a - PAD, b + PAD
    key = [r["locus"], r["state"], r["design"], r["seed"]]
    cnr = glob.glob(os.path.join(DATA, r["run_dir"], "collect", "BV173*.cnr"))
    cns = glob.glob(os.path.join(DATA, r["run_dir"], "collect", "BV173*.call.cns"))
    assert len(cnr) == 1 and len(cns) == 1, r["run_dir"]
    for x in rows(cnr[0]):
        if x["chromosome"] == chrom and int(x["end"]) > lo and int(x["start"]) < hi:
            bins.append(key + [chrom, x["start"], x["end"], x["gene"][:40], x["log2"], x["depth"], x["weight"]])
    for x in rows(cns[0]):
        if x["chromosome"] == chrom and int(x["end"]) > lo and int(x["start"]) < hi:
            segs.append(key + [chrom, x["start"], x["end"], x["log2"], x["cn"], x["probes"]])
    n += 1
with open(os.path.join(RES, "cnvkit_nocen_bins_window.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["locus", "state", "design", "seed", "chrom", "start", "end", "bin_name", "log2", "depth", "weight"])
    w.writerows(bins)
with open(os.path.join(RES, "cnvkit_nocen_segments_window.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["locus", "state", "design", "seed", "chrom", "start", "end", "log2", "cn", "probes"])
    w.writerows(segs)
print("runs", n, "bins", len(bins), "segments", len(segs))
