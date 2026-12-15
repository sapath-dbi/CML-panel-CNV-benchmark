import csv
import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "scripts"))
import adapters

THRESHOLDS = (-1.1, -0.25, 0.2, 0.7)


def haploid_x(log2):
    for i, t in enumerate(THRESHOLDS):
        if log2 <= t:
            return i // 2
    return math.ceil(2 ** log2)


def events(raw, library):
    sex, regions = adapters.DONOR_SEX[library], adapters.capture(library)
    for r in csv.DictReader(open(adapters.one(raw, "*.call.cns"), encoding="utf-8"), delimiter="\t"):
        chrom = r["chromosome"]
        for s, e, par in adapters.pieces(chrom, int(r["start"]) + 1, int(r["end"]), sex, regions):
            cn = haploid_x(float(r["log2"]) + 1) if chrom == "chrX" and sex == "XY" and not par else float(r["cn"])
            kind = adapters.state(chrom, cn, sex, par)
            if kind:
                yield chrom, s, e, kind


adapters.convert(events)
