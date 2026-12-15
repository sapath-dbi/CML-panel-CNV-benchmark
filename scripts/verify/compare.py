import os
import re
import sys

import openpyxl
from docx import Document

REFERENCE, REBUILT = sys.argv[1], sys.argv[2]
IMAGES = (".png", ".pdf")
OUTSIDE = re.compile(r"[A-Za-z]:[\\/]|/home/|/mnt/|/Users/|\\\\wsl|https?://")
LOCAL = re.compile(r"(?<![A-Za-z])[A-Za-z]:[\\/](?![\\/])|/home/|/mnt/|/Users/|/media/|\\\\wsl")


def files(top):
    lines = open(os.path.join(top, "MANIFEST.tsv"), encoding="utf-8").read().splitlines()
    listed = {l.split("\t", 1)[1] for l in lines[2:]}
    roots = [os.path.join("paper_figures", d) for d in ("data", "figures", "tables")] + ["caller_events"]
    roots += [os.path.join("sensitivity", s, "caller_events") for s in sorted(os.listdir(os.path.join(top, "sensitivity")))]
    for base in ("tools",) + tuple(os.path.join("sensitivity", s, "tools") for s in sorted(os.listdir(os.path.join(top, "sensitivity")))):
        if os.path.isdir(os.path.join(top, base)):
            roots += [os.path.join(base, t, "benchmarking") for t in sorted(os.listdir(os.path.join(top, base)))]
    for s in sorted(os.listdir(os.path.join(top, "sensitivity"))):
        p = os.path.join(top, "sensitivity", s, "settings.tsv")
        if os.path.isfile(p):
            roots += [os.path.join("sensitivity", s, l.split("\t")[0]) for l in open(p, encoding="utf-8").read().splitlines()[1:] if l.strip()]
    on_disk = {os.path.relpath(os.path.join(dp, f), top).replace("\\", "/") for r in roots for dp, _, fs in os.walk(os.path.join(top, r)) for f in fs}
    unlisted = sorted(on_disk - listed)
    if unlisted:
        problems.append("outputs on disk but not in MANIFEST.tsv of %s: %s" % (top, ", ".join(unlisted[:10])))
    return lines[0], listed


def workbook(path):
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    return {ws.title: [tuple(r) for r in ws.iter_rows(values_only=True)] for ws in wb}


def document(path):
    d = Document(path)
    return [p.text for p in d.paragraphs] + [c.text for t in d.tables for r in t.rows for c in r.cells] + [len(d.inline_shapes)]


problems = []
(head_a, a), (head_b, b) = files(REFERENCE), files(REBUILT)
if head_a != head_b:
    problems.append("inputs differ: " + head_a + " | " + head_b)
if a != b:
    problems.append("file lists differ: " + ", ".join(sorted(a ^ b)[:10]))
counts = {"text": 0, "workbook": 0, "document": 0, "image": 0}
for f in sorted(a & b):
    if f == "MANIFEST.tsv":
        continue
    pa, pb = os.path.join(REFERENCE, f), os.path.join(REBUILT, f)
    if f.endswith(IMAGES):
        counts["image"] += 1
        continue
    if f.endswith(".xlsx"):
        kind, same = "workbook", workbook(pa) == workbook(pb)
    elif f.endswith(".docx"):
        kind, same = "document", document(pa) == document(pb)
    else:
        kind, same = "text", open(pa, "rb").read() == open(pb, "rb").read()
    counts[kind] += 1
    if not same:
        problems.append("differs: " + f)
print("compared byte for byte:", counts["text"], "| workbooks by cell values:", counts["workbook"], "| documents by text:", counts["document"],
      "| images not compared, their value files are among the text files:", counts["image"])

scripts = [os.path.join(dp, f) for top in ("scripts", os.path.join("paper_figures", "code")) for dp, _, fs in os.walk(os.path.join(REBUILT, top)) for f in fs
           if f.endswith((".py", ".sh", ".json", ".lock")) and "cnv-benchmark" not in dp and os.path.join("scripts", "run") not in dp]
runs = [os.path.join(dp, f) for top in (os.path.join("scripts", "run"), os.path.join("truth", "build"), os.path.join("simulation", "scripts"), "tools", "sensitivity")
        for dp, _, fs in os.walk(os.path.join(REBUILT, top)) for f in fs if f.endswith((".py", ".sh", ".R", ".jl", ".cfg")) or f == "params" or "Dockerfile" in f]
for p, pattern in [(p, LOCAL if p.endswith("_text.json") else OUTSIDE) for p in scripts] + [(p, LOCAL) for p in runs]:
    for n, line in enumerate(open(p, encoding="utf-8"), start=1):
        if p.endswith("compare.py") and ("OUTSIDE = " in line or "LOCAL = " in line):
            continue
        if pattern.search(line):
            problems.append("path or address outside the folder: %s line %d" % (os.path.relpath(p, REBUILT).replace("\\", "/"), n))
print("scripts checked for paths outside the folder:", len(scripts), "| run scripts checked for local paths:", len(runs))
if problems:
    sys.exit("\n".join(problems))
print("rebuild matches the reference")
