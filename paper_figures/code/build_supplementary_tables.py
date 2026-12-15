import csv
import json
import math
import os
import re

import openpyxl
from openpyxl.cell.rich_text import CellRichText, TextBlock
from openpyxl.cell.text import InlineFont
from openpyxl.styles import Alignment, Font
from openpyxl.utils import get_column_letter

from data import DOC, TEXT, out

ORDER = ["CNVkit", "Control-FREEC", "CNV-Z", "DECoN", "ExomeDepth", "panelcn.MOPS", "exomeCopy", "ClinCNV", "SavvyCNV", "CODEX2", "Manta", "DELLY"]
TOKEN = re.compile(r"(\*\*.+?\*\*|\*.+?\*|\^.+?\^|\[\[.+?\]\])")
NUMBER = re.compile(r"-?(?:\d{1,3}(?:,\d{3})+|\d+)(?:\.(\d+))?")
CITE = re.compile(r"\[(@[^\]]+)\]")
TEXT_COLUMNS = {"Chr"}
BOLD = Font(bold=True)
WRAP = Alignment(wrap_text=True, vertical="top")


def read(path, delimiter=","):
    with open(path, encoding="utf-8", newline="") as fh:
        return [row for row in csv.reader(fh, delimiter=delimiter) if row]


NUMBERS = {key: int(n) for key, n, _ in read(os.path.join(TEXT, "references.tsv"), delimiter="\t")[1:]}


def cite(text):
    return CITE.sub(lambda m: "[%s]" % ",".join(str(n) for n in sorted(NUMBERS[k.lstrip("@")] for k in m.group(1).split(","))), text)


def ratio(v):
    return "–" if v == "NA" else f"{float(v):.2f}"


def callers(entry):
    by_name = {row[0].split(" (")[0]: row for row in read(os.path.join(TEXT, entry["file"]), delimiter="\t")[1:]}
    rows, groups, seen = [], [], []
    for name in ORDER:
        *row, group = by_name[name]
        if not seen or group != seen[-1]:
            assert group not in seen, name
            seen.append(group)
            groups.append(len(rows))
            rows.append([group])
        row[0] = row[0].replace(" (b)", "^b^")
        row[6] = re.sub(r" \(([a-z])\)$", r"^\1^", row[6])
        rows.append(row)
    return rows, groups


def caller_settings(entry):
    by_name = {row[0]: row for row in read(os.path.join(TEXT, entry["file"]), delimiter="\t")[1:]}
    return [[re.sub(r" \(([a-z])\)$", r"^\1^", v) for v in by_name[name]] for name in ORDER], []


def software(entry):
    data = read(os.path.join(TEXT, entry["file"]), delimiter="\t")
    assert data[0] == entry["header"]
    return data[1:], []


def wgs_array(entry):
    rows, groups, seen = [], [], None
    for comparison, group, *values in read(out(entry["file"]))[1:]:
        if comparison != seen:
            groups.append(len(rows))
            rows.append([comparison])
            seen = comparison
        rows.append([group] + values)
    return rows, groups


def plain_table(entry):
    return read(out(entry["file"]))[1:], []


def shared_calls(entry):
    data = read(out(entry["file"]))[1:]
    events = [len(r[3].split("; ")) for r in data]
    assert (len(data), sum(events), sum(n > 1 for n in events)) == (9, 10, 1)
    return [r[:4] + [f"*{r[4]}*" if r[4] else ""] + [c.replace("*", "^*^") for c in r[5:]] for r in data], []


def caller_pairs(entry):
    data = read(out(entry["file"]))
    col = {name: i for i, name in enumerate(data[0])}
    rows = []
    for r in data[1:]:
        if r[col["Type"]] != "all":
            continue
        mark = "^*^" if r[col["F1 above both callers alone"]] == "yes" else ""
        rows.append([f'{r[col["Caller 1"]]} + {r[col["Caller 2"]]}{mark}'] + [r[col[k]] for k in ("TP", "FN", "FP")] + [ratio(r[col[k]]) for k in ("Precision", "Recall", "F1")]
                    + [f'{ratio(r[col["F1 of caller 1 alone"]])} / {ratio(r[col["F1 of caller 2 alone"]])}'])
    return rows, []


def match_threshold(entry):
    rows = []
    for r in read(out(entry["file"]))[1:]:
        cells = [r[0]]
        for k in range(4):
            tp, fn, fp, p, rec, f1, rank = r[1 + 7 * k:8 + 7 * k]
            cells += [f"{ratio(p)} / {ratio(rec)}", f"{ratio(f1)} ({rank})"]
        rows.append(cells)
    return rows, []


def sensitivity_callers(entry):
    rows, groups, seen = [], [], None
    for caller, analysis, line, tp, fn, fp, p, r, f in read(out(entry["file"]))[1:]:
        if (caller, analysis) != seen:
            seen = (caller, analysis)
            groups.append(len(rows))
            rows.append([f"{caller}, {analysis}"])
        rows.append([line, tp, fn, fp, ratio(p), ratio(r), ratio(f)])
    return rows, groups


def usage(entry):
    values = {r[0]: r[1:] for r in read(out(entry["file"]))[1:]}
    return [[name] + values[name] for name in ORDER], []


def goi_targets(entry):
    return [[f"*{g}*", n] for g, n in read(out(entry["file"]))[1:]], []


def truth_events(entry):
    mean = {r[0]: r[-1] for r in read(out("table_truth_event_targets_summary.csv"))[1:]}
    entry["note"] = entry["note"].format(gains=mean["Gains"], losses=mean["Losses"])
    return [r[:5] + [", ".join(f"*{g}*" for g in r[5].split(", "))] + r[6:] for r in read(out(entry["file"]))[1:]], []


def plain(text):
    return TOKEN.sub(lambda m: m.group(0)[1:-1] if m.group(0)[0] == "[" else m.group(0).strip("*^"), text)


def rich(text, bold=False):
    parts = [p for p in TOKEN.split(text) if p]
    if not any(TOKEN.fullmatch(p) for p in parts):
        return text
    blocks = []
    for part in parts:
        b, i, sup = bold, False, False
        if part.startswith("[["):
            part = f"[{part[2:-2]}]"
        elif part.startswith("**"):
            part, b = part[2:-2], True
        elif part.startswith("*"):
            part, i = part[1:-1], True
        elif part.startswith("^"):
            part, sup = part[1:-1], True
        blocks.append(TextBlock(InlineFont(b=b or None, i=i or None, vertAlign="superscript" if sup else None), part))
    return CellRichText(blocks)


def number(text):
    s = text.replace("−", "-")
    m = NUMBER.fullmatch(s)
    if not m or (s.lstrip("-").startswith("0") and len(s.lstrip("-")) > 1 and "." not in s):
        return None, None
    dec = len(m.group(1)) if m.group(1) else 0
    fmt = ("#,##0" if "," in s else "0") + ("." + "0" * dec if dec else "")
    return (float(s.replace(",", "")) if dec else int(s.replace(",", ""))), fmt


def sheet(wb, entry, rows, groups, top):
    ws = wb.create_sheet(entry["label"])
    header = entry["header"]
    title = ws.cell(1, 1, rich(f"{entry['label']}. {entry['title']}", bold=True))
    title.font = BOLD
    head = 3
    if top:
        for k, label in enumerate(top):
            c = 2 + 2 * k
            cell = ws.cell(head, c, label)
            cell.font = BOLD
            cell.alignment = Alignment(horizontal="center", vertical="top")
            ws.merge_cells(start_row=head, start_column=c, end_row=head, end_column=c + 1)
        head += 1
    for c, h in enumerate(header, start=1):
        cell = ws.cell(head, c, rich(h, bold=True))
        cell.font = BOLD
        cell.alignment = WRAP
    lengths = [[max(len(w) for w in plain(h).split())] for h in header]
    for i, row in enumerate(rows):
        r = head + 1 + i
        if i in groups:
            ws.cell(r, 1, rich(f"*{row[0]}*"))
            continue
        assert len(row) == len(header), entry["label"]
        for c, v in enumerate(row, start=1):
            v = cite(str(v))
            if not v:
                continue
            value, fmt = (None, None) if header[c - 1] in TEXT_COLUMNS else number(v)
            cell = ws.cell(r, c, value if fmt else rich(v))
            if fmt:
                cell.number_format = fmt
            cell.alignment = WRAP
            lengths[c - 1].append(len(plain(v)))
    widths = [min(max(max(n) + 2, 8), 50) for n in lengths]
    for c, w in enumerate(widths, start=1):
        ws.column_dimensions[get_column_letter(c)].width = w
    end = head + len(rows) + 2
    text = cite(entry["note"])
    note = ws.cell(end, 1, rich(text))
    note.alignment = WRAP
    ws.merge_cells(start_row=end, start_column=1, end_row=end, end_column=len(header))
    ws.row_dimensions[end].height = min(409, 15 * (math.ceil(len(plain(text)) / (sum(widths) * 1.1)) + 1))
    ws.freeze_panes = ws.cell(head + 1, 1)


LAYOUT = {"callers.tsv": callers, "table_wgs_array.csv": wgs_array, "table_shared_calls.csv": shared_calls, "table_capture_gap.csv": plain_table, "table_caller_pairs.csv": caller_pairs,
          "table_usage.csv": usage, "table_match_threshold.csv": match_threshold, "table_sensitivity_callers.csv": sensitivity_callers, "caller_settings.tsv": caller_settings,
          "software.tsv": software, "table_goi_targets.csv": goi_targets, "cell_lines.tsv": software, "table_truth_events.csv": truth_events}
text = json.load(open(os.path.join(TEXT, "supplementary_text.json"), encoding="utf-8"))
labels = [e["label"] for e in text["tables"]]
assert labels == [f"Table S{k}" for k in range(1, len(labels) + 1)], labels
wb = openpyxl.Workbook()
wb.remove(wb.active)
for entry in text["tables"]:
    rows, groups = LAYOUT[entry["file"]](entry)
    sheet(wb, entry, rows, groups, entry.get("groups"))
wb.save(os.path.join(DOC, "Supplementary_Tables.xlsx"))
print(len(wb.sheetnames), "sheets:", ", ".join(wb.sheetnames))
