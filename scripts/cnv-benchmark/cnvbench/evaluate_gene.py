#!/usr/bin/env python3
"""Gene-level (event-detection) evaluation of caller input vs bedified truth.

Match(T, I)  [same chr, same cnv type, both reportable]:
  1. fully-contained gene SET identical:            FULL(T) == FULL(I)
  2. genes cut by the left breakpoint identical, and I.start lies within each
     such gene's +/-TOL-exon window around T.start  (window from T, strand-aware)
  3. same for the right breakpoint: I.end vs T.end

reportable = event overlaps >=1 canonical exon. Non-reportable events
(entirely intronic/intergenic) are RECORD-ONLY: logged, excluded from TP/FP/FN.

Input is filtered to --cnv-types (same scope as truth) so out-of-scope calls
are not counted as FP.

File format (TSV, NO header): chr start end cnv cn id (1-based inclusive).
Gene/exon BEDs are 0-based half-open (UCSC); converted internally.
"""
import argparse
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C            # noqa: E402
from gene_model import GeneModel  # noqa: E402


def match(Tp, Ip):
    if Tp["full"] != Ip["full"]:
        return False
    if set(Tp["cutL_win"]) != Ip["cutL_keys"]:
        return False
    if any(not (lo <= Ip["s"] <= hi) for lo, hi in Tp["cutL_win"].values()):
        return False
    if set(Tp["cutR_win"]) != Ip["cutR_keys"]:
        return False
    if any(not (lo <= Ip["e"] <= hi) for lo, hi in Tp["cutR_win"].values()):
        return False
    return True


def main():
    ap = argparse.ArgumentParser(description="Gene-level CNV event-detection eval.")
    ap.add_argument("--truth", required=True)
    ap.add_argument("--input", required=True)
    ap.add_argument("--gene-bed", required=True, help="canonical gene-span BED (6 col)")
    ap.add_argument("--exon-bed", required=True, help="canonical exon BED (8 col)")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--tol", type=int, default=2, help="exon tolerance (+/- exons)")
    ap.add_argument("--cnv-types", default=",".join(C.CANONICAL_TYPES))
    args = ap.parse_args()

    out = args.out_dir
    os.makedirs(out, exist_ok=True)
    allowed = C.parse_cnv_types(args.cnv_types)
    TOL = args.tol

    truth = C.load_events(args.truth, "truth")
    inp = C.load_events(args.input, "input", allow_empty=True)
    # A caller with zero calls is a real result: precision undefined, recall 0.
    truth, _ = C.filter_by_type(truth, allowed)
    inp, inp_oos = C.filter_by_type(inp, allowed)
    C.assert_chr_overlap(truth, inp)

    sys.stderr.write("[gene-level] loading gene model...\n")
    gm = GeneModel(args.gene_bed, args.exon_bed)
    # Reportability uses the SHARED common.overlaps_exon so this matches the
    # bedify pre-filter and the breakpoint/overlap evaluators bit-for-bit.
    exon_idx = C.load_exon_index(args.exon_bed)

    def reportable(ev):
        return C.overlaps_exon(exon_idx, ev["chr"], ev["start"], ev["end"])

    t_rep = [t for t in truth if reportable(t)]
    t_ro  = [t for t in truth if not reportable(t)]
    i_rep = [r for r in inp if reportable(r)]
    i_ro  = [r for r in inp if not reportable(r)]

    for i, t in enumerate(t_rep, 1): t["tid"] = f"T{i:05d}"
    for i, r in enumerate(i_rep, 1): r["iid"] = f"I{i:05d}"

    # windows use the requested tol
    def prof(ev, is_truth):
        c, s, e = ev["chr"], ev["start"], ev["end"]
        cutL = gm.cut_genes(c, s); cutR = gm.cut_genes(c, e)
        p = {"full": gm.full_genes(c, s, e), "s": s, "e": e,
             "cutL_keys": set(cutL), "cutR_keys": set(cutR)}
        if is_truth:
            # pos= keeps each window self-inclusive, so a byte-identical call can
            # never fail to match its own truth. See GeneModel.window.
            p["cutL_win"] = {k: gm.window(g, gm.locus(g, s), TOL, pos=s) for k, g in cutL.items()}
            p["cutR_win"] = {k: gm.window(g, gm.locus(g, e), TOL, pos=e) for k, g in cutR.items()}
        return p

    # Collapse truth rows this metric cannot tell apart: if a call matching truth
    # A would also match truth B, they are one event as far as gene-level scoring
    # can see, and counting both lets a caller gain recall by emitting duplicates.
    # See common.collapse_equivalent.
    _tp_all = {t["tid"]: prof(t, True) for t in t_rep}
    _ip_all = {t["tid"]: prof(t, False) for t in t_rep}
    t_rep, n_tdup = C.collapse_equivalent(
        t_rep,
        lambda a, b: (a["chr"] == b["chr"] and a["cnv"] == b["cnv"]
                      and match(_tp_all[b["tid"]], _ip_all[a["tid"]])))
    for i, t in enumerate(t_rep, 1):
        t["tid"] = f"T{i:05d}"

    tprof = {t["tid"]: prof(t, True) for t in t_rep}
    iprof = {r["iid"]: prof(r, False) for r in i_rep}

    t_by_chr = defaultdict(list)
    for t in t_rep: t_by_chr[t["chr"]].append(t)

    # Candidate pairs first, then a ONE-TO-ONE assignment -- same rule as the
    # breakpoint and overlap families, so all three agree that a truth event can
    # be credited to at most one call and redundant rows become FPs rather than
    # extra TPs.
    t_pos = {t["tid"]: k for k, t in enumerate(t_rep)}
    cands, flips = [], []
    for r in i_rep:
        Ip = iprof[r["iid"]]; matched = []; flip = False
        for t in t_by_chr.get(r["chr"], []):
            if r["start"] > t["end"] or t["start"] > r["end"]:
                continue
            if not match(tprof[t["tid"]], Ip):
                continue
            if t["cnv"] == r["cnv"]:
                matched.append(t_pos[t["tid"]])
            else:
                flip = True                 # same event geometry, opposite cnv type
        cands.append(sorted(matched))
        flips.append(flip)

    pair = C.max_matching(cands, len(t_rep))

    found = set(); tp = []; fp = []
    for i, r in enumerate(i_rep):
        k = pair[i]
        if k is not None:
            tid = t_rep[k]["tid"]
            found.add(tid); tp.append((r, [tid]))
        else:
            # type_flip = right event, wrong direction. FP here; the truth it flips
            # against stays FN below -> a flip is BOTH an FP and an FN by design.
            if cands[i]:
                reason = "duplicate_of_matched_truth"
            elif flips[i]:
                reason = "type_flip"
            else:
                reason = "gene_mismatch"
            fp.append((r, reason))
    fn = [t for t in t_rep if t["tid"] not in found]

    def w(path, rows, header):
        with open(os.path.join(out, path), "w") as f:
            f.write(header + "\n")
            for line in rows:
                f.write(line + "\n")

    w("tp.tsv", [f'{r["iid"]}\t{C.ev_line(r)}\t{",".join(tids)}' for r, tids in tp],
      "#iid\tchr\tstart\tend\tcnv\tcn\tid\tmatched_tids")
    w("fp.tsv", [f'{r["iid"]}\t{C.ev_line(r)}\t{reason}' for r, reason in fp],
      "#iid\tchr\tstart\tend\tcnv\tcn\tid\treason")
    w("fn.tsv", [f'{t["tid"]}\t{C.ev_line(t)}' for t in fn],
      "#tid\tchr\tstart\tend\tcnv\tcn\tid")
    w("record_only.truth.tsv", [C.ev_line(t) for t in t_ro], "#chr\tstart\tend\tcnv\tcn\tid")
    w("record_only.input.tsv", [C.ev_line(r) for r in i_ro], "#chr\tstart\tend\tcnv\tcn\tid")

    nTP, nFP, nFN, nfound = len(tp), len(fp), len(fn), len(found)
    fp_flip = sum(1 for _, x in fp if x == "type_flip")
    fp_gm = sum(1 for _, x in fp if x == "gene_mismatch")
    fp_dup = sum(1 for _, x in fp if x == "duplicate_of_matched_truth")
    prec = nTP / (nTP + nFP) if (nTP + nFP) else float("nan")
    rec = nfound / len(t_rep) if t_rep else float("nan")
    # See evaluate.py: the gated precision excludes out-of-scope-type and
    # non-exonic calls, which makes it gameable by relabelling or relocating
    # noise. Report precision over every submitted call alongside it.
    n_submitted = len(i_rep) + len(i_ro) + len(inp_oos)
    prec_all = nTP / n_submitted if n_submitted else float("nan")
    # 0 precision AND 0 recall is a real score of zero, not missing data.
    # Emitting nan here let downstream averaging silently SKIP the worst
    # performers (pandas drops nan by default), inflating the mean.
    if prec == 0.0 and rec == 0.0:
        f1 = 0.0
    else:
        f1 = (2 * prec * rec / (prec + rec)) if (prec + rec) else float("nan")
    summary = (
        f"truth (bedified)   : {args.truth}\n"
        f"input (caller)     : {args.input}\n"
        f"gene bed           : {args.gene_bed}\n"
        f"exon bed           : {args.exon_bed}\n"
        f"cnv types in scope : {sorted(allowed)}\n"
        f"exon tolerance     : +/-{TOL} exons\n"
        f"--- reportability ---\n"
        f"truth reportable   : {len(t_rep)}  (record-only/intronic: {len(t_ro)}; {n_tdup} collapsed as indistinguishable at this tolerance)\n"
        f"input reportable   : {len(i_rep)}  (record-only/intronic: {len(i_ro)}; out-of-scope: {len(inp_oos)})\n"
        f"--- counts (gene-level / event-detection) ---\n"
        f"TP (input-side)    : {nTP}\n"
        f"FP (input-side)    : {nFP}\n"
        f"   duplicate       : {fp_dup}\n"
        f"   type_flip       : {fp_flip}\n"
        f"   gene_mismatch   : {fp_gm}\n"
        f"FN (truth-side)    : {nFN}\n"
        f"truth matched      : {nfound}/{len(t_rep)}\n"
        f"--- metrics ---\n"
        f"calls submitted    : {n_submitted}  (scored: {len(i_rep)}; dropped out-of-scope: {len(inp_oos)}; dropped non-exonic: {len(i_ro)})\n"
        f"precision (gated)  : {C.fmt_metric(prec)}\n"
        f"precision (ALL)    : {C.fmt_metric(prec_all)}   # TP / every submitted call; not gameable by relabelling or relocating noise\n"
        f"recall             : {C.fmt_metric(rec)}\n"
        f"f1                 : {C.fmt_metric(f1)}\n"
    )
    with open(os.path.join(out, "summary.gene.txt"), "w") as f:
        f.write(summary)
    sys.stdout.write(summary)


if __name__ == "__main__":
    main()
