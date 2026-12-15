import csv
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "scripts"))
import adapters


def events(raw, library):
    sample, seen = library.rsplit("_", 1)[0] + "_DNA", set()
    for r in csv.DictReader(open(adapters.one(raw, "decon_%s.txt" % library), encoding="utf-8"), delimiter="\t"):
        if sample not in r["Sample"] or r["CNV.ID"] in seen:
            continue
        seen.add(r["CNV.ID"])
        yield adapters.norm(r["Chromosome"]), int(r["Start"]), int(r["End"]), "loss" if r["CNV.type"] == "deletion" else "gain"


adapters.convert(events)
