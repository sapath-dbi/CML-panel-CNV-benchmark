import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "scripts"))
import adapters


def events(raw, library):
    sex, regions = adapters.DONOR_SEX[library], adapters.capture(library)
    for line in open(adapters.one(raw, "*_CNVs"), encoding="utf-8"):
        c = line.rstrip("\n").split("\t")
        chrom, cn = adapters.norm(c[0]), float(c[3])
        for s, e, par in adapters.pieces(chrom, int(c[1]) + 1, int(c[2]), sex, regions):
            kind = adapters.state(chrom, cn, sex, par)
            if kind:
                yield chrom, s, e, kind


adapters.convert(events)
