import csv
import glob
import json
import os
import re

from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_BREAK, WD_COLOR_INDEX
from docx.oxml.ns import qn
from docx.shared import Cm, Inches, Pt

from data import DOC, LIBS, MIN_FRACTION, PANELS, SENSITIVITY, TEXT, TOOLS_DIR, TRUTH, array_events, bench, capture_targets, clip_to_capture, out, truth_platforms, tsv

FONT = "Arial"
WORDS = dict(enumerate(["zero", "one", "two", "three", "four", "five", "six", "seven", "eight", "nine"]))
TOKEN = re.compile(r"(\*\*.+?\*\*|\*.+?\*|\^.+?\^|\[\[.+?\]\])")


def add_runs(par, text, size=None, bold=None, highlight=False):
    for part in TOKEN.split(text):
        if not part:
            continue
        b, i, sup, mark = bold, None, None, highlight
        if part.startswith("[["):
            part, mark = f"[{part[2:-2]}]", True
        elif part.startswith("**"):
            part, b = part[2:-2], True
        elif part.startswith("*"):
            part, i = part[1:-1], True
        elif part.startswith("^"):
            part, sup = part[1:-1], True
        run = par.add_run(part)
        run.bold = b
        run.italic = i
        if sup:
            run.font.superscript = True
        if size:
            run.font.size = Pt(size)
        if mark:
            run.font.highlight_color = WD_COLOR_INDEX.YELLOW
    return par


def para(doc, text, size=None, bold=None, align=None, after=None, keep=False, highlight=False):
    p = doc.add_paragraph()
    add_runs(p, text, size=size, bold=bold, highlight=highlight)
    if align is not None:
        p.alignment = align
    if after is not None:
        p.paragraph_format.space_after = Pt(after)
    if keep:
        p.paragraph_format.keep_with_next = True
    return p


def page_break(doc):
    doc.add_paragraph().add_run().add_break(WD_BREAK.PAGE)


def methods_values():
    v = {}
    rescue = list(csv.DictReader(open(os.path.join(TRUTH, "highcn_rescue.tsv"), encoding="utf-8"), delimiter="\t"))
    truth = {r[5]: name for name in ("BV173", "K562", "KCL22", "OM9_22") for r in tsv(TRUTH, f"{name}.truth.tsv")}
    rescued = {name: sum(r["decision"] == "rescue" and r["sample"] == sample for r in rescue) for sample, name in truth.items()}
    assert set(rescued.values()) == {0, rescued["K562"]} and rescued["K562"] > 0
    samples = {r["sample"]: r["line"] for r in rescue}
    lines = sorted(set(samples.values()))
    further = [n for n in lines if n not in rescued]
    assert len(samples) == 2 * len(lines) and len(lines) == 4 + len(further)
    v.update(wgs_samples=len(samples), wgs_further=WORDS[len(further)], rescued_K562=rescued["K562"], wgs_further_names=", ".join(further[:-1]) + " and " + further[-1])
    targets = capture_targets("V1")
    for name, key in (("OM9_22", "array"), ("BV173", "bv173_array")):
        array = tsv(TRUTH, f"{name}.array.tsv")
        shifted = [r for r in array if abs((int(r[2]) - int(r[1]) + 1) / (int(r[7]) - int(r[6]) + 1) - 1) > 0.05]
        v.update({f"{key}_mapped": len(array), f"{key}_shifted": len(shifted), f"{key}_blocks_left_out": sum(int(r[-1]) > 0 for r in array),
                  f"{key}_shifted_capture": sum(bool(clip_to_capture(r[0], int(r[1]), int(r[2]), targets)) for r in shifted),
                  f"{key}_capture": sum(bool(clip_to_capture(r[0], int(r[1]), int(r[2]), targets)) for r in array),
                  f"{key}_kept": len(array_events(name)), f"{key}_kept_capture": sum(bool(clip_to_capture(r[0], int(r[1]), int(r[2]), targets)) for r in array_events(name))})
    platforms = [p for lib, _, _ in LIBS for _, p in truth_platforms(lib)]
    assert "array only" not in platforms
    v.update(array_total_capture=v["array_kept_capture"] + v["bv173_array_kept_capture"], array_truth=platforms.count("both"))
    v["min_fraction"] = f"{MIN_FRACTION:.0f}"
    genes = [r[0] for r in tsv(PANELS, "annotation", "GOI_genes.txt")]
    v.update(goi_count=len(genes))
    assert v["array_shifted_capture"] == 0 and v["bv173_array_shifted_capture"] == 2
    assert not any(tsv(bench(lib, "cnvkit"), "jaccard", "gt_bedified", "dropped.duplicate_after_snap.tsv") for lib, _, _ in LIBS)
    n = int(re.search(r"cohort (\d+)", open(os.path.join(SENSITIVITY, "cnvz_V1_loo", "tools", "cnv_z", "resources", "cnvz_loo_V1.log"), encoding="utf-8").read()).group(1))
    bound = (n - 1) / n ** 0.5
    assert bound < 2.3
    v["cnvz_bound_V1"] = f"{bound:.2f}"
    default = glob.glob(os.path.join(TOOLS_DIR, "cnv_z", "raw", "*", "*.csv"))
    assert len(default) == 2 * len(LIBS) and all(len(tsv(p)) == 1 for p in default)
    return v


def methods(doc, entry, values):
    para(doc, entry["title"], size=12, bold=True, keep=True, after=6)
    for section in entry["sections"]:
        para(doc, section["heading"], size=10.5, bold=True, keep=True, after=3)
        for block in section["paragraphs"]:
            para(doc, block.format(**values), align=WD_ALIGN_PARAGRAPH.JUSTIFY, after=6)


def figure(doc, entry):
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.keep_with_next = True
    shape = p.add_run().add_picture(out(entry["file"]), width=Inches(6.6))
    if shape.height > Inches(8.0):
        ratio = Inches(8.0) / shape.height
        shape.height = Inches(8.0)
        shape.width = int(shape.width * ratio)
    para(doc, f"**{entry['label']}. {entry['title']}** " + " ".join(entry["legend"]), size=9, align=WD_ALIGN_PARAGRAPH.JUSTIFY, after=4)


text = json.load(open(os.path.join(TEXT, "supplementary_text.json"), encoding="utf-8"))
doc = Document()
doc.core_properties.author = ""
doc.core_properties.last_modified_by = ""
doc.core_properties.comments = ""
sec = doc.sections[0]
sec.page_width, sec.page_height = Cm(21.0), Cm(29.7)
sec.left_margin = sec.right_margin = sec.top_margin = sec.bottom_margin = Cm(2.0)
normal = doc.styles["Normal"]
normal.font.name = FONT
normal.font.size = Pt(10)
normal.element.rPr.rFonts.set(qn("w:eastAsia"), FONT)

para(doc, text["heading"], size=16, bold=True)
para(doc, text["title"], size=11)
para(doc, "This file contains:", after=3)
for line in ("Supplementary Methods", f"Titles of Supplementary Tables S1 to S{len(text['tables'])}", f"Supplementary Figures (S1 to S{len(text['figures'])})", "References"):
    para(doc, f"•\t{line}", after=0)
page_break(doc)
methods(doc, text["methods"], methods_values())
para(doc, "Supplementary Tables", size=12, bold=True, keep=True, after=6)
para(doc, f"Supplementary Tables S1 to S{len(text['tables'])} are provided as a Microsoft Excel file.", after=6)
for entry in text["tables"]:
    para(doc, f"Supplementary {entry['label']}. {entry['title']}", after=3)
page_break(doc)
para(doc, "Supplementary Figures", size=12, bold=True, keep=True, after=6)
for k, entry in enumerate(text["figures"]):
    if k:
        page_break(doc)
    figure(doc, entry)
page_break(doc)
para(doc, "References", size=12, bold=True, keep=True, after=6)
for k, entry in enumerate(text["references"], start=1):
    para(doc, f"{k}.\t{entry}", after=3)
doc.save(os.path.join(DOC, "Supplementary_Materials.docx"))
