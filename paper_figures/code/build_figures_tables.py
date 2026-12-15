import csv
import json
import os
import re

from docx import Document
from docx.enum.section import WD_ORIENT
from docx.enum.table import WD_CELL_VERTICAL_ALIGNMENT, WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_COLOR_INDEX
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Inches, Pt, Twips

from data import DOC, GROUP, GROUPS, TEXT, out

FONT = "Times New Roman"
PAGE_W, PAGE_H = 11.69, 8.27
MARGIN_LR, MARGIN_TB = 0.98, 0.70
TEXT_W = PAGE_W - 2 * MARGIN_LR
TEXT_H = PAGE_H - 2 * MARGIN_TB
TABLE_WIDTHS = {7: [1.8, 1.2, 1.2, 1.2, 1.2, 1.2, 1.2], 6: [1.8, 1.2, 1.2, 1.2, 1.2, 1.2],
                20: [880, 1080, 2200, 800, 800, 800] + [530] * 12 + [480, 600]}
TOKEN = re.compile(r"(\*\*.+?\*\*|==.+?==)")
ITALIC = re.compile(r"(\*[^*]+\*)")


def add_runs(par, text, size=12, bold=None):
    for part in TOKEN.split(text):
        if not part:
            continue
        b, hl = bold, False
        if part.startswith("**"):
            part, b = part[2:-2], True
        elif part.startswith("=="):
            part, hl = part[2:-2], True
        for piece in ITALIC.split(part):
            if not piece:
                continue
            italic = len(piece) > 2 and piece[0] == piece[-1] == "*"
            run = par.add_run(piece[1:-1] if italic else piece)
            run.bold = b
            if italic:
                run.italic = True
            run.font.size = Pt(size)
            run.font.name = FONT
            run._element.rPr.rFonts.set(qn("w:eastAsia"), FONT)
            if hl:
                run.font.highlight_color = WD_COLOR_INDEX.YELLOW
    return par


def para(doc, text, size=12, bold=None, page_break=False, keep=False):
    p = doc.add_paragraph()
    add_runs(p, text, size=size, bold=bold)
    p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    p.paragraph_format.space_after = Pt(6)
    p.paragraph_format.page_break_before = page_break
    p.paragraph_format.keep_with_next = keep
    return p


def set_border(cell, **edges):
    tcPr = cell._tc.get_or_add_tcPr()
    borders = tcPr.find(qn("w:tcBorders"))
    if borders is None:
        borders = OxmlElement("w:tcBorders")
        tcPr.append(borders)
    for edge, size in edges.items():
        el = borders.find(qn(f"w:{edge}"))
        if el is None:
            el = OxmlElement(f"w:{edge}")
            borders.append(el)
        el.set(qn("w:val"), "single")
        el.set(qn("w:sz"), str(size))
        el.set(qn("w:space"), "0")
        el.set(qn("w:color"), "000000")


def vertical(cell):
    tcPr = cell._tc.get_or_add_tcPr()
    direction = OxmlElement("w:textDirection")
    direction.set(qn("w:val"), "btLr")
    tcPr.append(direction)
    cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER


def margins(cell, twips):
    tcPr = cell._tc.get_or_add_tcPr()
    mar = OxmlElement("w:tcMar")
    for side in ("left", "right"):
        el = OxmlElement(f"w:{side}")
        el.set(qn("w:w"), str(twips))
        el.set(qn("w:type"), "dxa")
        mar.append(el)
    tcPr.append(mar)


def header_height(row, inches):
    trPr = row._tr.get_or_add_trPr()
    height = OxmlElement("w:trHeight")
    height.set(qn("w:val"), str(int(inches * 1440)))
    height.set(qn("w:hRule"), "atLeast")
    trPr.append(height)


def table(doc, title, header, rows, note, first, group_rows=(), header_groups=(), vertical_cols=(), total_row=0, left_cols=(0,)):
    para(doc, f"**{title}**", page_break=not first, keep=True)
    ncol = len(header)
    weights = TABLE_WIDTHS[ncol]
    scale = TEXT_W / sum(weights)
    top = 1 if header_groups else 0
    t = doc.add_table(rows=1 + top + len(rows), cols=ncol)
    t.alignment = WD_TABLE_ALIGNMENT.CENTER
    t.autofit = False
    if header_groups:
        spanned = set()
        for label, start, span in header_groups:
            cell = t.cell(0, start)
            p = cell.paragraphs[0]
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            p.paragraph_format.space_before = p.paragraph_format.space_after = Pt(2)
            add_runs(p, label, size=8, bold=True)
            if span > 1:
                cell = cell.merge(t.cell(0, start + span - 1))
            set_border(cell, bottom=4)
            margins(cell, 20)
            spanned.update(range(start, start + span))
        for c in range(ncol):
            t.cell(0, c).width = Inches(weights[c] * scale)
            t.cell(0, c).vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
        for c in set(range(ncol)) - spanned:
            p = t.cell(0, c).paragraphs[0]
            p.paragraph_format.space_before = p.paragraph_format.space_after = Pt(2)
            mark = OxmlElement("w:rPr")
            sz = OxmlElement("w:sz")
            sz.set(qn("w:val"), "16")
            mark.append(sz)
            p._p.get_or_add_pPr().append(mark)
    for r, values in enumerate([header] + rows):
        is_group = (r - 1) in group_rows
        r += top
        for c, value in enumerate(values):
            cell = t.cell(r, c)
            cell.width = Inches(weights[c] * scale)
            if is_group and c > 0:
                continue
            p = cell.paragraphs[0]
            p.paragraph_format.space_before = Pt(4 if is_group else 2)
            p.paragraph_format.space_after = Pt(2)
            p.paragraph_format.keep_with_next = True
            p.alignment = WD_ALIGN_PARAGRAPH.LEFT if (c in left_cols or is_group) else WD_ALIGN_PARAGRAPH.CENTER
            for i, line in enumerate(str(value).split("\n")):
                if i:
                    p.runs[-1].add_break()
                add_runs(p, line, size=8, bold=True if r == top else None)
            if is_group:
                for run in p.runs:
                    run.italic = True
            if r == top and c in vertical_cols:
                vertical(cell)
                p.alignment = None
                p.paragraph_format.left_indent = p.paragraph_format.right_indent = Twips(113)
                if "\n" in str(value):
                    margins(cell, 40)
            elif r == top and header_groups:
                cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.BOTTOM
        if is_group:
            t.cell(r, 0).merge(t.cell(r, ncol - 1))
            if r > top + 1:
                set_border(t.cell(r, 0), top=4)
    if vertical_cols:
        header_height(t.rows[top], 1520 / 1440)
    for c in range(ncol):
        set_border(t.cell(0, c), top=8)
        set_border(t.cell(top, c), bottom=4)
        set_border(t.cell(top + len(rows), c), bottom=8)
        if total_row:
            set_border(t.cell(top + len(rows), c), top=4)
    if total_row > 1:
        t.cell(top + len(rows), 0).merge(t.cell(top + len(rows), total_row - 1))
    gap = doc.add_paragraph()
    gap.paragraph_format.space_after = Pt(0)
    gap.paragraph_format.keep_with_next = True
    gap.add_run().font.size = Pt(4)
    for part in note.split("\n"):
        para(doc, part, size=10)


def split_caption(entry):
    caption = entry["caption"]
    label = caption[:caption.index(". ") + 2]
    rest = caption[len(label):]
    end = rest.index(". ") + 1 if ". " in rest else len(rest)
    title, body = rest[:end], rest[end:].strip()
    if entry["remove"]:
        body = (" " + body).replace(entry["remove"], "").strip()
    for marker in entry["paragraph_starts"]:
        assert marker in body, marker
        body = body.replace(marker, "\n" + marker)
    body = re.sub(r"(?<=\. )(?=\([A-D]\) )", "\n", body)
    blocks = [b.strip() for b in body.split("\n") if b.strip()]
    return f"{label}{title}", [re.sub(r"^(\([A-D]\))", r"**\1**", b) for b in blocks]


def figure(doc, entry):
    title, blocks = split_caption(entry)
    para(doc, f"**{title}**", page_break=True)
    for block in blocks:
        para(doc, block)
    if entry["abbreviations"]:
        para(doc, f"Abbreviations: {entry['abbreviations']}")
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.page_break_before = True
    shape = p.add_run().add_picture(out(entry["file"]), width=Inches(TEXT_W))
    limit = Inches(TEXT_H - 0.05)
    if shape.height > limit:
        ratio = limit / shape.height
        shape.height = limit
        shape.width = int(shape.width * ratio)


def read(name):
    with open(out(name), encoding="utf-8", newline="") as fh:
        return list(csv.reader(fh))


def truth_table(name):
    raw = read(name)
    recs = [dict(zip(raw[0], r)) for r in raw[1:]]
    arrays = {r["Cell line"] for r in recs if r["Platform"] == "SNP array"}
    rows, groups, platform = [], [], None
    for rec in recs:
        if rec["Platform"] != platform:
            platform = rec["Platform"]
            groups.append(len(rows))
            rows.append([platform] + [""] * (len(raw[0]) - 2))
        rows.append([rec[h] + ("*" if h == "Total" and rec["Cell line"] in arrays else "") for h in raw[0][1:]])
    return raw[0][1:], rows, tuple(groups)


def truth_values():
    raw, venn = read("table_truth.csv"), list(csv.DictReader(open(out("figure_platform_venn_values.csv"), encoding="utf-8")))
    assert all(int(r["array_only"]) == 0 for r in venn)
    return dict(array_events=sum(int(r[4]) for r in raw[1:] if r[0] == "SNP array"), array_truth=sum(int(r["detected_by_array"]) for r in venn), truth_events=sum(int(r["truth_events"]) for r in venn))


def calls_table(name):
    raw = read(name)
    rows, groups, seen = [], [], []
    for r in raw[1:]:
        if not seen or GROUP[r[0]] != seen[-1]:
            assert GROUP[r[0]] not in seen, r[0]
            seen.append(GROUP[r[0]])
            groups.append(len(rows))
            rows.append([seen[-1]] + [""] * (len(r) - 1))
        rows.append(r)
    return ["Caller" if h == "Tool" else h for h in raw[0]], rows, tuple(groups)


text = json.load(open(os.path.join(TEXT, "main_text.json"), encoding="utf-8"))
doc = Document()
doc.core_properties.author = ""
doc.core_properties.last_modified_by = ""
doc.core_properties.comments = ""
sec = doc.sections[0]
sec.orientation = WD_ORIENT.LANDSCAPE
sec.page_width, sec.page_height = Inches(PAGE_W), Inches(PAGE_H)
sec.left_margin = sec.right_margin = Inches(MARGIN_LR)
sec.top_margin = sec.bottom_margin = Inches(MARGIN_TB)
normal = doc.styles["Normal"]
normal.font.name = FONT
normal.font.size = Pt(12)
normal.element.rPr.rFonts.set(qn("w:eastAsia"), FONT)

def goi_table(name):
    raw = read(name)
    header, rows = raw[0], [list(r) for r in raw[1:]]
    header = ["Copy number" if h == "Copy number (WGS)" else h for h in header]
    header[-1] = header[-1].replace(" + ", " +\n")
    for r in rows[:-1]:
        r[1] = f"*{r[1]}*"
    first, last = header.index("CNVkit"), header.index("Callers")
    callers = header[first:last]
    groups = []
    for c, caller in enumerate(callers):
        if groups and groups[-1][0] == GROUP[caller]:
            groups[-1][2] += 1
        else:
            assert GROUP[caller] not in [g[0] for g in groups], caller
            groups.append([GROUP[caller], first + c, 1])
    assert [g[0] for g in groups] == [g for g, _ in GROUPS]
    short = [(re.sub(r" (read-depth )?callers$", "", g), start, span) for g, start, span in groups]
    assert last == len(header) - 2
    short.append(("Pair", last + 1, 1))
    return header, rows, (), dict(header_groups=short, vertical_cols=list(range(first, last + 2)), total_row=first, left_cols=(0, 1))


values = truth_values()
LAYOUT = {"table_truth.csv": truth_table, "table_calls.csv": calls_table, "table_goi_detection.csv": goi_table}
for k, entry in enumerate(text["tables"]):
    header, rows, groups, *extra = LAYOUT[entry["file"]](entry["file"])
    table(doc, entry["title"], header, rows, entry["note"].format(**values), k == 0, group_rows=groups, **(extra[0] if extra else {}))
    if entry["abbreviations"]:
        para(doc, f"Abbreviations: {entry['abbreviations']}", size=10)
for entry in text["figures"]:
    figure(doc, entry)
doc.save(os.path.join(DOC, "CML_CNV_Figures_Tables.docx"))
