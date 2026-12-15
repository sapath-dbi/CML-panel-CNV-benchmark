import csv


def expected(chrom, sex):
    if chrom == "chrY":
        return 1 if sex == "XY" else 0
    if chrom == "chrX":
        return 1 if sex == "XY" else 2
    return 2


def norm(c):
    return c if c.startswith("chr") else "chr" + c


def state(chrom, cn, sex):
    e = expected(chrom, sex)
    return None if cn == e else ("loss" if cn < e else "gain")


def cnvkit(path, sex, sid):
    for r in csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"):
        cn = float(r["cn"])
        s = state(r["chromosome"], cn, sex)
        if s:
            yield r["chromosome"], int(r["start"]) + 1, int(r["end"]), s, int(cn), sid


def freec(path, sex, sid):
    for line in open(path, encoding="utf-8"):
        c = line.rstrip("\n").split("\t")
        ch = norm(c[0])
        cn = float(c[3])
        s = state(ch, cn, sex)
        if s:
            yield ch, int(c[1]) + 1, int(c[2]), s, int(cn), sid


def decon(path, sid, match):
    seen = set()
    for r in csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"):
        if match not in r["Sample"] or r["CNV.ID"] in seen:
            continue
        seen.add(r["CNV.ID"])
        yield norm(r["Chromosome"]), int(r["Start"]), int(r["End"]), "loss" if r["CNV.type"] == "deletion" else "gain", "NA", sid


def events(path):
    for line in open(path, encoding="utf-8"):
        if line.strip():
            c = line.rstrip("\n").split("\t")
            yield c[0], int(c[1]), int(c[2]), c[3], c[4], c[5]
