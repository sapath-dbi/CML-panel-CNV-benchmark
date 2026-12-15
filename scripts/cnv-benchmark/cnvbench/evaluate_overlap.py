#!/usr/bin/env python3
"""Overlap-percentage (reciprocal-overlap) evaluation of caller input vs truth.

A third, size-aware metric family alongside breakpoint accuracy (evaluate.py)
and gene-level event detection (evaluate_gene.py). Instead of a +/-TOL bp rule
on each boundary, an input event matches a truth event iff they share the cnv
type and their interval overlap fraction reaches a threshold.

Overlap fraction (the 4-boundary formula): for two intervals the four sorted
boundaries give an intersection and a union-span; the fraction is

    overlap = intersection / union_span
            = (min(end1,end2) - max(start1,start2) + 1)
              ------------------------------------------------
              (max(end1,end2) - min(start1,start2) + 1)

The `+1` makes it consistent with the rest of cnvbench, which treats event
coordinates as 1-based *inclusive* (length of [s,e] is e-s+1). For Mb-scale CNVs
the +1 is negligible; drop it if you prefer the raw distance form. The fraction
is symmetric (reciprocal): it is high only when *both* events are mostly covered
by the other, so a tiny call inside a huge truth (or vice versa) scores low.

Classification (mirrors evaluate.py exactly, so FP is input-side and FN is
truth-side and computed independently):
  input matches >=1 truth (same type, overlap>=MIN) -> TP
  input matches 0 truth                             -> FP, sub-reason one of:
      type_flip    same place by overlap (>=MIN) but OPPOSITE cnv type
                   ("right location, wrong direction" — also leaves the truth FN)
      low_overlap  geometrically overlaps some truth but never reaches MIN
      no_overlap   touches no truth at all
  truth matched by >=1 input -> found ; else -> FN

A same-position/opposite-type event therefore counts as BOTH one FP (here) and
one FN (the unmatched truth) — by construction, not by special-casing.

Input is filtered to --cnv-types so out-of-scope caller calls are not FP.
"""
import argparse
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402


def overlap_pct(s1, e1, s2, e2):
    """Reciprocal overlap fraction for two 1-based inclusive intervals.

    Returns 0.0 when the intervals are disjoint (intersection <= 0).
    """
    inter = min(e1, e2) - max(s1, s2) + 1
    if inter <= 0:
        return 0.0
    span = max(e1, e2) - min(s1, s2) + 1
    return inter / span


def main():
    ap = argparse.ArgumentParser(description="Overlap-percentage CNV evaluation.")
    ap.add_argument("--truth", required=True, help="bedified ground truth TSV")
    ap.add_argument("--input", required=True, help="caller output TSV (raw coords)")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--min-overlap", type=float, default=0.5,
                    help="minimum reciprocal-overlap fraction to call a match "
                         "(0..1, inclusive >=; default 0.5)")
    ap.add_argument("--cnv-types", default=",".join(C.CANONICAL_TYPES),
                    help="comma-separated cnv types in scope (filters BOTH input and truth)")
    ap.add_argument("--exon-bed", default=None,
                    help="canonical exon BED; if given, non-reportable (entirely "
                         "intronic/intergenic) input is excluded as record-only, the "
                         "SAME gate the other metric families apply")
    ap.add_argument("--raw-truth", default=None)
    ap.add_argument("--truth-origin", default=None)
    args = ap.parse_args()

    out = args.out_dir
    os.makedirs(out, exist_ok=True)
    allowed = C.parse_cnv_types(args.cnv_types)
    MIN = args.min_overlap
    if not (0.0 <= MIN <= 1.0):
        C.die(f"--min-overlap must be in [0,1], got {MIN}")
    exon_idx = C.load_exon_index(args.exon_bed) if args.exon_bed else None

    truth = C.load_events(args.truth, "truth")
    inp = C.load_events(args.input, "input", allow_empty=True)
    # A caller with zero calls is a real result: precision undefined, recall 0.
    truth, _ = C.filter_by_type(truth, allowed)
    inp, inp_oos = C.filter_by_type(inp, allowed)
    raw, origin = None, None
    if args.raw_truth:
        origin_path = args.truth_origin or os.path.join(
            os.path.dirname(os.path.abspath(args.truth)), "bedified.origin.tsv")
        if not os.path.isfile(origin_path):
            C.die(f"truth origin file not found: {origin_path}. bedify.py writes "
                  f"bedified.origin.tsv next to bedified.tsv; --raw-truth needs it.")
        raw = C.load_events(args.raw_truth, "raw truth")
        C.assert_chr_overlap(raw, inp + inp_oos)
        raw, _ = C.filter_by_type(raw, allowed)
        origin = defaultdict(set)
        with open(origin_path, encoding="utf-8-sig") as fh:
            for line in fh:
                if not line.strip() or line.startswith("#"):
                    continue
                c, s, e, cnv, rs, re_ = line.rstrip("\n").split("\t")[:6]
                c = C.norm_chr(c)
                origin[(c, int(s), int(e), cnv)].add((c, int(rs), int(re_), cnv))
    if raw is None:
        C.assert_chr_overlap(truth, inp)
    with open(os.path.join(out, "input.out_of_scope.tsv"), "w") as f:
        for r in inp_oos:
            f.write(C.ev_line(r) + "\n")

    # Reportability gate (shared definition). Truth arrives already reportable
    # from bedify; re-filtering is a harmless safety net. Input is gated here.
    inp_ro = []
    if exon_idx is not None:
        truth, _ = C.split_reportable(truth, exon_idx)
        inp, inp_ro = C.split_reportable(inp, exon_idx)
    with open(os.path.join(out, "record_only.input.tsv"), "w") as f:
        f.write("#chr\tstart\tend\tcnv\tcn\tid\n")
        for r in inp_ro:
            f.write(C.ev_line(r) + "\n")

    # Collapse truth rows this metric cannot tell apart (see common.collapse_equivalent).
    equiv = (lambda a, b: (a["chr"] == b["chr"] and a["cnv"] == b["cnv"]
                           and overlap_pct(a["start"], a["end"],
                                           b["start"], b["end"]) >= MIN))
    truth_pre = truth
    truth, n_tdup = C.collapse_equivalent(truth, equiv)

    for i, t in enumerate(truth, 1):
        t["tid"] = f"T{i:05d}"

    raw_to_tids = defaultdict(set)
    if raw is not None:
        missing = [r for r in truth_pre
                   if (r["chr"], r["start"], r["end"], r["cnv"]) not in origin]
        if missing:
            m = missing[0]
            C.die(f"truth origin file does not match --truth: {len(missing)} bedified "
                  f"row(s) have no origin, e.g. {m['chr']}:{m['start']}-{m['end']} {m['cnv']}. "
                  f"Use the bedified.origin.tsv written with this bedified.tsv.")
        raw_keys = {(t["chr"], t["start"], t["end"], t["cnv"]) for t in raw}
        absent = sorted({pk for k, v in origin.items() if k[3] in allowed
                         for pk in v if pk not in raw_keys})
        if absent:
            a = absent[0]
            C.die(f"truth origin lists {len(absent)} raw event(s) not in --raw-truth, "
                  f"e.g. {a[0]}:{a[1]}-{a[2]} {a[3]}. Pass the file bedify was given as --gt.")
        origin_raw = {pk for v in origin.values() for pk in v}
        raw = [t for t in raw if (t["chr"], t["start"], t["end"], t["cnv"]) in origin_raw]
        kept_ids = {id(t) for t in truth}
        for r in truth_pre:
            rep = r if id(r) in kept_ids else next(k for k in truth if equiv(r, k))
            for pk in origin.get((r["chr"], r["start"], r["end"], r["cnv"]), ()):
                raw_to_tids[pk].add(rep["tid"])
    for i, r in enumerate(inp, 1):
        r["iid"] = f"I{i:05d}"

    tbc = defaultdict(list)
    for t in truth:
        tbc[t["chr"]].append(t)
    rbc = defaultdict(list)
    for t in raw or []:
        rbc[t["chr"]].append(t)

    # Candidate pairs first, then a ONE-TO-ONE assignment (see common.max_matching).
    # Scoring each call independently would let duplicate rows each claim the same
    # truth and bank a TP apiece, so precision would rise with output verbosity.
    t_index = {id(t): k for k, t in enumerate(truth)}
    cands, meta = [], []
    for r in inp:
        scored = []
        any_ov = False          # geometric overlap with any truth (any type)
        flip = False            # >=MIN overlap with a truth of the WRONG type
        best = 0.0              # best overlap reached against a same-type truth
        for t in tbc.get(r["chr"], []):
            pct = overlap_pct(r["start"], r["end"], t["start"], t["end"])
            if pct > 0:
                any_ov = True
            if r["cnv"] == t["cnv"]:
                if pct > 0 and pct >= MIN:
                    scored.append((pct, t_index[id(t)]))
                best = max(best, pct)
            elif pct > 0 and pct >= MIN:
                flip = True
        raw_hits = []
        for t in rbc.get(r["chr"], []):
            pct = overlap_pct(r["start"], r["end"], t["start"], t["end"])
            if pct > 0:
                any_ov = True
            if r["cnv"] == t["cnv"]:
                if pct > 0 and pct >= MIN:
                    raw_hits.append((pct, (t["chr"], t["start"], t["end"], t["cnv"])))
                best = max(best, pct)
            elif pct > 0 and pct >= MIN:
                flip = True
        scored.sort(key=lambda x: (-x[0], x[1]))     # best overlap preferred
        cands.append([k for _, k in scored])
        meta.append({"pct": {k: p for p, k in scored}, "raw": raw_hits,
                     "any_ov": any_ov, "flip": flip, "best": best})

    if raw is None:
        pair = C.max_matching(cands, len(truth))
    else:
        pair = [cands[i][0] if cands[i] else None for i in range(len(inp))]

    found = set()
    found_via_raw = set()
    n_raw_only = 0
    tp_rows, fp_rows = [], []
    for i, r in enumerate(inp):
        k = pair[i]
        if raw is not None and (cands[i] or meta[i]["raw"]):
            direct = {truth[j]["tid"] for j in cands[i]}
            via = set()
            for _, pk in meta[i]["raw"]:
                via |= raw_to_tids.get(pk, set())
            found |= direct
            found_via_raw |= via
            if not cands[i]:
                n_raw_only += 1
            hits = [(truth[j]["tid"], meta[i]["pct"][j]) for j in cands[i]]
            hits += [(f"raw:{pk[0]}:{pk[1]}-{pk[2]}", p) for p, pk in meta[i]["raw"]]
            tp_rows.append((r, hits))
        elif k is not None:
            t = truth[k]
            found.add(t["tid"])
            tp_rows.append((r, [(t["tid"], meta[i]["pct"][k])]))
        else:
            m = meta[i]
            if cands[i]:
                # reached the threshold, but every truth it could claim was already
                # claimed by another call -> a redundant row, not a new detection
                reason = "duplicate_of_matched_truth"
            elif m["flip"]:
                reason = "type_flip"
            elif m["any_ov"]:
                reason = "low_overlap"
            else:
                reason = "no_overlap"
            fp_rows.append((r, reason, m["best"]))

    n_found_raw_only = len(found_via_raw - found)
    found |= found_via_raw
    fn_rows = [t for t in truth if t["tid"] not in found]

    with open(os.path.join(out, "tp.tsv"), "w") as f:
        f.write("#iid\tchr\tstart\tend\tcnv\tcn\tid\tmatched_tids(overlap)\n")
        for r, hits in tp_rows:
            tag = ",".join(f"{tid}({pct:.3f})" for tid, pct in hits)
            f.write(f'{r["iid"]}\t{C.ev_line(r)}\t{tag}\n')
    with open(os.path.join(out, "fp.tsv"), "w") as f:
        f.write("#iid\tchr\tstart\tend\tcnv\tcn\tid\treason\tbest_same_type_overlap\n")
        for r, reason, best in fp_rows:
            f.write(f'{r["iid"]}\t{C.ev_line(r)}\t{reason}\t{best:.3f}\n')
    with open(os.path.join(out, "fn.tsv"), "w") as f:
        f.write("#tid\tchr\tstart\tend\tcnv\tcn\tid\n")
        for t in fn_rows:
            f.write(f'{t["tid"]}\t{C.ev_line(t)}\n')

    nTP, nFP, nFN = len(tp_rows), len(fp_rows), len(fn_rows)
    n_found = len(found)
    prec = nTP / (nTP + nFP) if (nTP + nFP) else float("nan")
    rec = n_found / len(truth) if truth else float("nan")
    # 0 precision AND 0 recall is a real score of zero, not missing data.
    # Emitting nan here let downstream averaging silently SKIP the worst
    # performers (pandas drops nan by default), inflating the mean.
    if prec == 0.0 and rec == 0.0:
        f1 = 0.0
    else:
        f1 = (2 * prec * rec / (prec + rec)) if (prec + rec) else float("nan")
    # See evaluate.py: the gated precision excludes out-of-scope-type and
    # non-exonic calls, which makes it gameable by relabelling or relocating
    # noise. Report precision over every submitted call alongside it.
    n_submitted = len(inp) + len(inp_oos) + len(inp_ro)
    prec_all = nTP / n_submitted if n_submitted else float("nan")
    fp_dup = sum(1 for _, x, _ in fp_rows if x == "duplicate_of_matched_truth")
    fp_flip = sum(1 for _, x, _ in fp_rows if x == "type_flip")
    fp_low = sum(1 for _, x, _ in fp_rows if x == "low_overlap")
    fp_no = sum(1 for _, x, _ in fp_rows if x == "no_overlap")

    summary = (
        f"truth (bedified)   : {args.truth}\n"
        f"input (caller)     : {args.input}\n"
        f"cnv types in scope : {sorted(allowed)}\n"
        f"min overlap (>=)   : {MIN:.3f}\n"
        f"exon reportability : {'ON' if exon_idx is not None else 'OFF'}\n"
        f"--- counts ---\n"
        f"truth events       : {len(truth)}  (reportable; {n_tdup} collapsed as indistinguishable at this threshold)\n"
        f"input events       : {len(inp)}  (out-of-scope: {len(inp_oos)}; record-only/non-exonic: {len(inp_ro)})\n"
        f"TP (input-side)    : {nTP}\n"
        f"FP (input-side)    : {nFP}\n"
        f"   duplicate       : {fp_dup}\n"
        f"   type_flip       : {fp_flip}\n"
        f"   low_overlap     : {fp_low}\n"
        f"   no_overlap      : {fp_no}\n"
        f"FN (truth-side)    : {nFN}\n"
        f"truth matched      : {n_found}/{len(truth)}\n"
        + (f"match rule         : bedified-or-raw, row-counted\n"
           f"raw truth          : {args.raw_truth}  ({len(raw)} events in scope)\n"
           f"TP via raw truth only          : {n_raw_only}\n"
           f"truth found via raw truth only : {n_found_raw_only}\n"
           if raw is not None else
           f"match rule         : bedified, one-to-one\n")
        + f"--- metrics ---\n"
        f"calls submitted    : {n_submitted}  (scored: {len(inp)}; dropped out-of-scope: {len(inp_oos)}; dropped non-exonic: {len(inp_ro)})\n"
        f"precision (gated)  : {C.fmt_metric(prec)}\n"
        f"precision (ALL)    : {C.fmt_metric(prec_all)}   # TP / every submitted call; not gameable by relabelling or relocating noise\n"
        f"recall             : {C.fmt_metric(rec)}\n"
        f"f1                 : {C.fmt_metric(f1)}\n"
    )
    with open(os.path.join(out, "summary.overlap.txt"), "w") as f:
        f.write(summary)
    sys.stdout.write(summary)


if __name__ == "__main__":
    main()
