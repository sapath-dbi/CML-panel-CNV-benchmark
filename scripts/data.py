import json
import os
import re

import openpyxl

from adapters import bed_regions

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPTS = os.path.join(ROOT, "scripts")
TRUTH = os.path.join(ROOT, "truth")
PANELS = os.path.join(TRUTH, "panels")
TOOLS_DIR = os.path.join(ROOT, "tools")
SENSITIVITY = os.path.join(ROOT, "sensitivity")
PAIRS = os.path.join(ROOT, "caller_pairs")
SCORING_TRUTH = os.path.join(ROOT, "scoring_truth")
PAPER = os.path.join(ROOT, "paper_figures")
DATA = os.path.join(PAPER, "data")
FIGURES = os.path.join(PAPER, "figures")
TABLES = os.path.join(PAPER, "tables")
TEXT = os.path.join(PAPER, "code")
DOC = os.path.join(ROOT, "manuscript")
DERIVED = ROOT
WORK = ROOT
INPUTS = os.path.join(ROOT, "INPUTS_SHA256SUMS")
DOCUMENTS = ("CML_CNV_Figures_Tables.docx", "Supplementary_Materials.docx", "Supplementary_Tables.xlsx")
RESULT_FILES = ("RESULTS.xlsx", "metrics_by_tool_library.csv", "metrics_pooled_by_tool.csv", "manuscript_numbers.tsv", "MANIFEST.tsv")
LIBS = [("BV173_V1", "BV173", "V1"), ("K562_V1", "K562", "V1"), ("KCL22_V1", "KCL22", "V1"), ("OM9_22_V1", "OM9;22", "V1")]
LENGTH_BINS = ((0, 1000), (1000, 10000), (10000, 100000), (100000, 10 ** 12))
MIN_FRACTION = 50.0
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e6e5e0"
GROUPS = [("Reference control-free read-depth callers", "#c33795"), ("Reference control-dependent read-depth callers", "#6620be"), ("Structural variant callers", "#9a210c")]
GROUP = {r[0].split(" (")[0]: r[-1] for r in [l.split("\t") for l in open(os.path.join(TEXT, "callers.tsv"), encoding="utf-8").read().splitlines()[1:] if l.strip()]}
CALLERS = [(tool, label, dict(GROUPS)[GROUP[label]], mark) for tool, label, mark in
           [("cnvkit", "CNVkit", "o"), ("control_freec", "Control-FREEC", "s"), ("decon", "DECoN", "o"), ("exomedepth", "ExomeDepth", "s"), ("panelcn_mops", "panelcn.MOPS", "^"),
            ("exomecopy", "exomeCopy", "D"), ("clincnv", "ClinCNV", "v"), ("savvycnv", "SavvyCNV", "p"), ("codex2", "CODEX2", "h"), ("manta", "Manta", "o"), ("delly", "DELLY", "s"),
            ("cnv_z", "CNV-Z", "X")]]
TOOLS = [("cnvkit", "CNVkit"), ("control_freec", "Control-FREEC"), ("cnv_z", "CNV-Z"), ("decon", "DECoN"), ("exomedepth", "ExomeDepth"),
         ("panelcn_mops", "panelcn.MOPS"), ("exomecopy", "exomeCopy"), ("clincnv", "ClinCNV"), ("savvycnv", "SavvyCNV"), ("codex2", "CODEX2"), ("manta", "Manta"), ("delly", "DELLY")]
SHORT = {"BV173_V1": "BV173", "K562_V1": "K562", "KCL22_V1": "KCL22", "OM9_22_V1": "OM9;22"}
GENE_LABEL = {"CDKN2B-AS1": "CDKN2B"}
LOSS_COLOR, GAIN_COLOR = "#6d61bd", "#c67253"
EVENT_COLORS = {("loss", 0): "#33239b", ("loss", 1): "#a79fe0", ("gain", 3): "#e6a98c", ("gain", 4): "#a63c1b"}


def raw(lib, tool, base=ROOT):
    return os.path.join(base, "tools", tool, "raw", lib)


def converter(tool, base=ROOT):
    own = os.path.join(base, "tools", tool, "convert.py")
    return own if os.path.isfile(own) else os.path.join(ROOT, "tools", tool, "convert.py")


def caller_events(lib, tool, base=ROOT):
    return os.path.join(base, "caller_events", tool, lib + ".tsv")


def sensitivity_analyses():
    return [os.path.join(SENSITIVITY, s) for s in sorted(os.listdir(SENSITIVITY)) if os.path.isdir(os.path.join(SENSITIVITY, s, "tools"))]


def setting_analyses():
    return [os.path.join(SENSITIVITY, s) for s in sorted(os.listdir(SENSITIVITY)) if os.path.isfile(os.path.join(SENSITIVITY, s, "settings.tsv"))]


def settings(base):
    lines = [l.split("\t") for l in open(os.path.join(base, "settings.tsv"), encoding="utf-8").read().splitlines() if l.strip()]
    return [dict(zip(lines[0], l)) for l in lines[1:]]


def scoring_truth(line):
    return os.path.join(SCORING_TRUTH, line + ".truth.tsv")


def copies(kind, cn):
    n = [int(x) for x in str(cn).split("~")]
    return min(n) if kind == "loss" else max(n)


def bench(lib, tool, base=ROOT):
    return os.path.join(base, "tools", tool, "benchmarking", lib)


def numbered():
    main = json.load(open(os.path.join(TEXT, "main_text.json"), encoding="utf-8"))
    supp = json.load(open(os.path.join(TEXT, "supplementary_text.json"), encoding="utf-8"))
    labels = {e["file"]: re.match(r"Table \d+", e["title"]).group(0) for e in main["tables"]}
    labels.update({e["file"]: re.match(r"Figure \d+", e["caption"]).group(0) for e in main["figures"]})
    labels.update({e["file"]: e["label"] for e in supp["tables"] + supp["figures"]})
    return {os.path.splitext(k)[0]: v.replace(" ", "") for k, v in labels.items() if not k.endswith(".tsv")}


NUMBERED = numbered()


def out(name):
    base, ext = os.path.splitext(name)
    if base in NUMBERED:
        label = NUMBERED[base]
        return os.path.join(FIGURES if label.startswith("Figure") else TABLES, "%s_%s%s" % (label, re.sub(r"^(figure|table)_", "", base), ext))
    return os.path.join(DATA, name)


def output_dirs():
    found = [DATA, FIGURES, TABLES]
    for base in [ROOT] + sensitivity_analyses():
        found.append(os.path.join(base, "caller_events"))
        tools = os.path.join(base, "tools")
        found += [os.path.join(tools, t, "benchmarking") for t in sorted(os.listdir(tools)) if os.path.isdir(os.path.join(tools, t))]
    found += [os.path.join(b, s["name"]) for b in setting_analyses() for s in settings(b)]
    return [SCORING_TRUTH] + found + [PAIRS]


def output_files():
    found = [os.path.join(ROOT, f) for f in RESULT_FILES] + [os.path.join(DOC, f) for f in DOCUMENTS]
    found += [os.path.join(s, f) for s in sensitivity_analyses() for f in RESULT_FILES[1:3]]
    found += [os.path.join(b, "ranking.csv") for b in setting_analyses()]
    return found


def results(sheet):
    ws = openpyxl.load_workbook(os.path.join(DERIVED, "RESULTS.xlsx"), read_only=True, data_only=True)[sheet]
    rows = list(ws.iter_rows(values_only=True))
    return [{k: (None if v == "NA" else v) for k, v in zip(rows[0], r)} for r in rows[1:]]


def tsv(*parts):
    return [l.rstrip("\n").split("\t") for l in open(os.path.join(*parts), encoding="utf-8") if l.strip() and not l.startswith("#")]


def merged(intervals):
    out = []
    for s, e in sorted(intervals):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def coverage(intervals, s, e):
    total, last = 0, s - 1
    for a, b in sorted((max(a, s), min(b, e)) for a, b in intervals if a <= e and b >= s):
        if b > last:
            total += b - max(a, last + 1) + 1
            last = b
    return total / (e - s + 1)


def capture_regions(panel):
    return bed_regions(os.path.join(PANELS, panel + ".bed"))


def on_target(chrom, start, end, regions):
    return any(start <= e and end >= s for s, e in regions.get(chrom, []))


def capture_targets(panel):
    out = {}
    for c, s, e, name, *_ in tsv(PANELS, panel + ".bed"):
        out.setdefault(c, []).append((int(s) + 1, int(e), name))
    return {c: sorted(v) for c, v in out.items()}


def clip_to_capture(chrom, start, end, targets):
    hit = merged((s, e) for s, e, _ in targets.get(chrom, []) if s <= end and e >= start)
    return (max(start, hit[0][0]), min(end, hit[-1][1])) if hit else None


def assessable_truth(lib):
    return tsv(bench(lib, "cnvkit"), "jaccard", "gt_bedified", "bedified.tsv")


def from_array(row):
    return row[5].endswith("_array")


def array_events(line):
    return [r for r in tsv(TRUTH, line + ".array.tsv") if float(r[8]) >= MIN_FRACTION]


def truth_platforms(lib):
    line = lib.rsplit("_", 1)[0]
    if not os.path.isfile(os.path.join(TRUTH, line + ".array.tsv")):
        return [(e, "WGS") for e in assessable_truth(lib)]
    array = {}
    for r in array_events(line):
        array.setdefault((r[0], r[3]), []).append((int(r[1]), int(r[2])))
    return [(e, "array only" if from_array(e) else "both" if coverage(array.get((e[0], e[3]), []), int(e[1]), int(e[2])) >= 0.5 else "WGS only") for e in assessable_truth(lib)]


def shared_events(lib, batch):
    line = lambda name: name.rsplit("_", 1)[0]
    others = [r for other in batch if line(other) != line(lib) for r in tsv(TRUTH, line(other) + ".truth.tsv")]
    return [any(o[0] == e[0] and o[3] == e[3] and int(o[1]) <= int(e[2]) and int(o[2]) >= int(e[1]) for o in others) for e in assessable_truth(lib)]


def scored_calls(lib, tool):
    d = os.path.join(bench(lib, tool), "jaccard")
    unclipped = {(r[0], r[4], r[5], r[3]): k for k, r in enumerate(tsv(d, "gt_bedified", "bedified.origin.tsv"))}
    out = []
    for r in tsv(d, "eval_overlap", "tp.tsv"):
        truth = {int(t[1:]) - 1 for t in re.findall(r"T\d+", r[7])} | {unclipped[(c, s, e, r[4])] for c, s, e in re.findall(r"raw:(chr\w+):(\d+)-(\d+)", r[7])}
        out.append(dict(tool=tool, chr=r[1], start=int(r[2]), end=int(r[3]), type=r[4], tp=True, truth=truth))
    return out + [dict(tool=tool, chr=r[1], start=int(r[2]), end=int(r[3]), type=r[4], tp=False, truth=set()) for r in tsv(d, "eval_overlap", "fp.tsv")]


def joined_calls(cs):
    parent = list(range(len(cs)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i in range(len(cs)):
        for j in range(i + 1, len(cs)):
            a, b = cs[i], cs[j]
            if a["tool"] != b["tool"] and a["chr"] == b["chr"] and a["type"] == b["type"] and a["start"] <= b["end"] and b["start"] <= a["end"]:
                parent[find(i)] = find(j)
    out = {}
    for i, c in enumerate(cs):
        out.setdefault(find(i), []).append(c)
    return list(out.values())


def describe_events(events, targets):
    names = []
    for e in events:
        for s, end, name in targets.get(e[0], []):
            name = GENE_LABEL.get(name, name)
            if s <= int(e[2]) and end >= int(e[1]) and name not in names:
                names.append(name)
    return "; ".join(f"{e[1]}–{e[2]} (CN {e[4]}, {(int(e[2]) - int(e[1]) + 1) / 1000:.1f} kb)" for e in events), ", ".join(names)


def truth_stats(lib, panel, wgs_only=False):
    d = os.path.join(bench(lib, "cnvkit"), "jaccard", "gt_bedified")
    events = [r for r in tsv(d, "bedified.tsv") if not (wgs_only and from_array(r))]
    text = open(os.path.join(d, "summary.bedify.txt"), encoding="utf-8").read()
    array = lambda name: sum(from_array(r) for r in tsv(d, name)) if wgs_only and os.path.getsize(os.path.join(d, name)) else 0
    added = sum(from_array(r) for r in tsv(scoring_truth(lib.rsplit("_", 1)[0]))) if wgs_only else 0
    g = lambda rx: int(re.search(rx, text).group(1))
    capture = {}
    for c, s, e, *_ in tsv(PANELS, panel + ".bed"):
        capture.setdefault(c, []).append((int(s) + 1, int(e)))
    capture = {c: merged(v) for c, v in capture.items()}
    truth = {}
    for c, s, e, *_ in events:
        truth.setdefault(c, []).append((int(s), int(e)))
    inside = sum(max(0, min(e, te) - max(s, ts) + 1) for c, iv in capture.items() for s, e in iv for ts, te in merged(truth.get(c, [])))
    total = sum(e - s + 1 for iv in capture.values() for s, e in iv)
    lens = [int(e[2]) - int(e[1]) + 1 for e in events]
    return dict(events=events, lengths=lens, wgs_events=g(r"gt events \(raw\)\s*:\s*(\d+)") - added, out_of_capture=g(r"dropped out-of-cov\s*:\s*(\d+)") - array("dropped.out_of_coverage.tsv"),
                capture_gap=g(r"dropped intronic\s*:\s*(\d+)") - array("dropped.intronic.tsv"), collapsed=g(r"collapsed duplicate\s*:\s*(\d+)") - array("dropped.duplicate_after_snap.tsv"),
                captured_bp=total, captured_bp_in_truth=inside)
