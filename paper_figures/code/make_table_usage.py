import csv
import os

from data import TOOLS_DIR, out

PANEL = "V1"
ROWS = [("CNVkit", "cnvkit"), ("Control-FREEC", "freec"), ("DECoN", "decon"), ("CNV-Z", "cnvz_depth"), ("ExomeDepth", "exomedepth"), ("panelcn.MOPS", "panelcn_mops"),
        ("exomeCopy", "exomecopy"), ("ClinCNV", "clincnv"), ("SavvyCNV", "savvycnv"), ("CODEX2", "codex2"), ("Manta", "manta"), ("DELLY", "delly")]


def table(*parts):
    return list(csv.DictReader(open(os.path.join(TOOLS_DIR, *parts), encoding="utf-8"), delimiter="\t"))


usage = {r["caller"]: r for t in sorted(os.listdir(TOOLS_DIR)) for r in table(t, "resources", "usage.tsv") if r["panel"] == PANEL and r["exit"] == "0"}
rows = []
for name, caller in ROWS:
    r = usage[caller]
    t, m = int(r["wall_s"]) / 60, int(r["peak_anon_mib"]) / 1024
    rows.append({"tool": name, "wall_min": f"{t:.1f}", "peak_GiB": f"{m:.1f}"})
with open(out("table_usage.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, rows[0].keys())
    w.writeheader()
    w.writerows(rows)
for r in rows:
    print(r)
