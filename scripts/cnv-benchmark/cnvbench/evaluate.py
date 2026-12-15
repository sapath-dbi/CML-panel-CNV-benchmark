#!/usr/bin/env python3
"""Evaluate caller input against bedified ground truth.

Match rule (input event vs truth event, same chr):
  cnv type identical  AND  |in_start - t_start| < TOL  AND  |in_end - t_end| < TOL
  (CN value ignored).

Classification:
  input matches >=1 truth -> TP (input-side)
  input matches 0 truth   -> FP  (sub-reason: no_overlap / boundary_or_type)
  truth matched by >=1 input -> found ; else -> FN (truth-side)

Input is filtered to --cnv-types so out-of-scope caller calls are not counted
as FP (keeps precision honest when the benchmark is scoped, e.g. gain/loss only).
"""
import argparse
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402


def overlaps(a_s, a_e, b_s, b_e):
    return a_s <= b_e and b_s <= a_e


def main():
    ap = argparse.ArgumentParser(description="Evaluate caller input vs bedified ground truth.")
    ap.add_argument("--truth", required=True, help="bedified ground truth TSV")
    ap.add_argument("--input", required=True, help="caller output TSV (raw coords)")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--tol", type=int, default=50, help="boundary tolerance bp (strict <)")
    ap.add_argument("--cnv-types", default=",".join(C.CANONICAL_TYPES),
                    help="comma-separated cnv types in scope (filters BOTH input and truth)")
    ap.add_argument("--exon-bed", default=None,
                    help="canonical exon BED; if given, non-reportable (entirely "
                         "intronic/intergenic) input is excluded as record-only, the "
                         "SAME gate the other metric families apply")
    args = ap.parse_args()

    out = args.out_dir
    os.makedirs(out, exist_ok=True)
    allowed = C.parse_cnv_types(args.cnv_types)
    TOL = args.tol
    if TOL < 1:
        C.die(f"--tol must be >= 1, got {TOL}. The rule is a strict '<', so --tol 0 "
              f"can never match -- even a byte-identical caller would score 0.")
    exon_idx = C.load_exon_index(args.exon_bed) if args.exon_bed else None

    truth = C.load_events(args.truth, "truth")
    inp = C.load_events(args.input, "input", allow_empty=True)
    # A caller with zero calls is a real result: precision undefined, recall 0.
    truth, _ = C.filter_by_type(truth, allowed)
    inp, inp_oos = C.filter_by_type(inp, allowed)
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
    truth, n_tdup = C.collapse_equivalent(
        truth,
        lambda a, b: (a["chr"] == b["chr"] and a["cnv"] == b["cnv"]
                      and abs(a["start"] - b["start"]) < TOL
                      and abs(a["end"] - b["end"]) < TOL))

    for i, t in enumerate(truth, 1):
        t["tid"] = f"T{i:05d}"
    for i, r in enumerate(inp, 1):
        r["iid"] = f"I{i:05d}"

    tbc = defaultdict(list)
    for t in truth:
        tbc[t["chr"]].append(t)

    # Candidate pairs first, then a ONE-TO-ONE assignment (see common.max_matching),
    # so duplicate rows cannot each claim the same truth and bank a TP apiece.
    t_index = {id(t): k for k, t in enumerate(truth)}
    cands, meta = [], []
    for r in inp:
        scored, any_ov, flip = [], False, False
        for t in tbc.get(r["chr"], []):
            if overlaps(r["start"], r["end"], t["start"], t["end"]):
                any_ov = True
            dev = abs(r["start"] - t["start"]) + abs(r["end"] - t["end"])
            within = (abs(r["start"] - t["start"]) < TOL
                      and abs(r["end"] - t["end"]) < TOL)
            if r["cnv"] == t["cnv"] and within:
                scored.append((dev, t_index[id(t)]))
            elif within:                       # same place (within TOL), opposite cnv type
                flip = True
        scored.sort()                          # smallest total boundary error first
        cands.append([k for _, k in scored])
        meta.append({"any_ov": any_ov, "flip": flip})

    pair = C.max_matching(cands, len(truth))

    found = set()
    tp_rows, fp_rows = [], []
    for i, r in enumerate(inp):
        k = pair[i]
        if k is not None:
            found.add(truth[k]["tid"])
            tp_rows.append((r, [truth[k]["tid"]]))
        else:
            # type_flip = right location, wrong direction. Counted as FP here, and the
            # unmatched truth stays FN below -> a flip is BOTH an FP and an FN by design.
            if cands[i]:
                reason = "duplicate_of_matched_truth"
            elif meta[i]["flip"]:
                reason = "type_flip"
            elif meta[i]["any_ov"]:
                reason = "boundary_or_type"
            else:
                reason = "no_overlap"
            fp_rows.append((r, reason))

    fn_rows = [t for t in truth if t["tid"] not in found]

    with open(os.path.join(out, "tp.tsv"), "w") as f:
        f.write("#iid\tchr\tstart\tend\tcnv\tcn\tid\tmatched_tids\n")
        for r, tids in tp_rows:
            f.write(f'{r["iid"]}\t{C.ev_line(r)}\t{",".join(tids)}\n')
    with open(os.path.join(out, "fp.tsv"), "w") as f:
        f.write("#iid\tchr\tstart\tend\tcnv\tcn\tid\treason\n")
        for r, reason in fp_rows:
            f.write(f'{r["iid"]}\t{C.ev_line(r)}\t{reason}\n')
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
    # The gated precision above excludes calls dropped as out-of-scope-type or as
    # non-exonic. Reporting only that number is gameable: a caller with 60 correct
    # calls plus 3000 junk calls parked in introns -- or labelled with a type
    # outside --cnv-types -- measures precision 1.0000, because the denominator,
    # not the detection, is doing the work. Also report precision over EVERY
    # submitted call so output-style gaming cannot hide. Publish both.
    n_submitted = len(inp) + len(inp_oos) + len(inp_ro)
    prec_all = nTP / n_submitted if n_submitted else float("nan")
    fp_no = sum(1 for _, x in fp_rows if x == "no_overlap")
    fp_bt = sum(1 for _, x in fp_rows if x == "boundary_or_type")
    fp_dup = sum(1 for _, x in fp_rows if x == "duplicate_of_matched_truth")
    fp_flip = sum(1 for _, x in fp_rows if x == "type_flip")

    summary = (
        f"truth (bedified)   : {args.truth}\n"
        f"input (caller)     : {args.input}\n"
        f"cnv types in scope : {sorted(allowed)}\n"
        f"tolerance (bp, <)  : {TOL}\n"
        f"exon reportability : {'ON' if exon_idx is not None else 'OFF'}\n"
        f"--- counts ---\n"
        f"truth events       : {len(truth)}  (reportable; {n_tdup} collapsed as indistinguishable at this tolerance)\n"
        f"input events       : {len(inp)}  (out-of-scope: {len(inp_oos)}; record-only/non-exonic: {len(inp_ro)})\n"
        f"TP (input-side)    : {nTP}\n"
        f"FP (input-side)    : {nFP}\n"
        f"   duplicate       : {fp_dup}\n"
        f"   type_flip       : {fp_flip}\n"
        f"   boundary_or_type: {fp_bt}\n"
        f"   no_overlap      : {fp_no}\n"
        f"FN (truth-side)    : {nFN}\n"
        f"truth matched      : {n_found}/{len(truth)}\n"
        f"--- metrics ---\n"
        f"calls submitted    : {n_submitted}  (scored: {len(inp)}; dropped out-of-scope: {len(inp_oos)}; dropped non-exonic: {len(inp_ro)})\n"
        f"precision (gated)  : {C.fmt_metric(prec)}\n"
        f"precision (ALL)    : {C.fmt_metric(prec_all)}   # TP / every submitted call; not gameable by relabelling or relocating noise\n"
        f"recall             : {C.fmt_metric(rec)}\n"
        f"f1                 : {C.fmt_metric(f1)}\n"
    )
    with open(os.path.join(out, "summary.eval.txt"), "w") as f:
        f.write(summary)
    sys.stdout.write(summary)


if __name__ == "__main__":
    main()
