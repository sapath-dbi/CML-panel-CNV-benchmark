#!/usr/bin/env python3
"""Snap ground-truth CNV coordinates onto BED-covered (assay-detectable) regions.

Per chromosome:
  T-start in any BED interval -> result-start = T-start
    else                       -> snap to nearest bed-start > T-start
  T-end   in any BED interval -> result-end   = T-end
    else                       -> snap to nearest bed-end   < T-end
  DROP (out_of_coverage) if T-start > all bed-end OR T-end < all bed-start
  DROP (intronic)        if result-start > result-end (event entirely in a gap)

Optionally pre-filters ground truth by cnv type (--cnv-types).
"""
import argparse
import os
import sys
from bisect import bisect_left, bisect_right

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402


def snap_start(t, starts, ends):
    i = bisect_right(starts, t) - 1
    if i >= 0 and ends[i] >= t:
        return t
    nxt = bisect_right(starts, t)
    return starts[nxt] if nxt < len(starts) else None


def snap_end(t, starts, ends):
    i = bisect_right(starts, t) - 1
    if i >= 0 and ends[i] >= t:
        return t
    prv = bisect_left(ends, t) - 1
    return ends[prv] if prv >= 0 else None


def main():
    ap = argparse.ArgumentParser(description="Bedify (snap) ground truth to BED coverage.")
    ap.add_argument("--gt", required=True, help="ground truth TSV (6 cols, no header)")
    ap.add_argument("--bed", required=True, help="capture BED (>=3 cols, no header)")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--cnv-types", default=",".join(C.CANONICAL_TYPES),
                    help="comma-separated cnv types to KEEP (default: all)")
    ap.add_argument("--exon-bed", default=None,
                    help="canonical exon BED; if given, snapped truth that does NOT "
                         "overlap any exon is dropped (non-exonic) so the bedified "
                         "truth is the SAME reportable set all three metrics use")
    args = ap.parse_args()

    out = args.out_dir
    os.makedirs(out, exist_ok=True)
    allowed = C.parse_cnv_types(args.cnv_types)
    exon_idx = C.load_exon_index(args.exon_bed) if args.exon_bed else None

    gt = C.load_events(args.gt, "ground truth")
    # Normalize the capture BED to a disjoint interval set (warns on overlaps but
    # continues), and write the unified BED actually used for snapping.
    bed, bed_stats = C.normalize_bed_by_chr(args.bed)
    norm_path = os.path.join(out, "normalized_capture.bed")
    with open(norm_path, "w") as fb:
        for chrom, (starts, ends) in bed.items():
            for s, e in zip(starts, ends):
                # Written back as a real 0-based half-open BED. The in-memory
                # intervals are 1-based inclusive, so undo the +1 applied at load;
                # otherwise re-feeding this file to --bed shifts every start again.
                fb.write(f"{chrom}\t{s - 1}\t{e}\n")

    gt_kept, gt_type_dropped = C.filter_by_type(gt, allowed)
    with open(os.path.join(out, "dropped.type_excluded.tsv"), "w") as f:
        for r in gt_type_dropped:
            f.write(C.ev_line(r) + "\n")

    f_kept = open(os.path.join(out, "bedified.tsv"), "w")
    f_ooc = open(os.path.join(out, "dropped.out_of_coverage.tsv"), "w")
    f_int = open(os.path.join(out, "dropped.intronic.tsv"), "w")
    f_nex = open(os.path.join(out, "dropped.non_exonic.tsv"), "w")
    f_dup = open(os.path.join(out, "dropped.duplicate_after_snap.tsv"), "w")
    f_org = open(os.path.join(out, "bedified.origin.tsv"), "w")
    f_org.write("#chr\tstart\tend\tcnv\traw_start\traw_end\tcn\tid\n")

    n_total = len(gt_kept)
    n_kept = n_ooc = n_int = n_nex = n_nochr = n_s = n_e = n_dup = 0
    snapped_seen = set()

    for r in gt_kept:
        chrom, ts, te = r["chr"], r["start"], r["end"]
        if chrom not in bed:
            n_nochr += 1; n_ooc += 1
            f_ooc.write(C.ev_line(r) + "\n"); continue
        starts, ends = bed[chrom]
        if ts > ends[-1] or te < starts[0]:
            n_ooc += 1; f_ooc.write(C.ev_line(r) + "\n"); continue
        rs = snap_start(ts, starts, ends)
        re_ = snap_end(te, starts, ends)
        if rs is None or re_ is None:
            n_ooc += 1; f_ooc.write(C.ev_line(r) + "\n"); continue
        if rs > re_:
            n_int += 1; f_int.write(C.ev_line(r) + "\n"); continue
        if exon_idx is not None and not C.overlaps_exon(exon_idx, chrom, rs, re_):
            # in capture coverage but off every canonical exon -> non-reportable.
            # Written with the SNAPPED coords (the form the evaluators would see).
            n_nex += 1
            f_nex.write(f'{chrom}\t{rs}\t{re_}\t{r["cnv"]}\t{r["cn"]}\t{r["id"]}\n')
            continue
        if rs != ts: n_s += 1
        if re_ != te: n_e += 1
        # Snapping can map several DISTINCT truth events onto byte-identical
        # coordinates (e.g. when they sit in the same capture gap). Those
        # duplicates are an artefact of OUR clipping, not of the biology or of
        # any caller, and left in place they inflate the recall denominator and
        # the "truth events" count reported in the paper. Collapse them here and
        # report how many collapsed.
        key = (chrom, rs, re_, r["cnv"])
        f_org.write(f'{chrom}\t{rs}\t{re_}\t{r["cnv"]}\t{ts}\t{te}\t{r["cn"]}\t{r["id"]}\n')
        if key in snapped_seen:
            n_dup += 1
            f_dup.write(f'{chrom}\t{rs}\t{re_}\t{r["cnv"]}\t{r["cn"]}\t{r["id"]}\n')
            continue
        snapped_seen.add(key)
        f_kept.write(f'{chrom}\t{rs}\t{re_}\t{r["cnv"]}\t{r["cn"]}\t{r["id"]}\n')
        n_kept += 1

    f_kept.close(); f_ooc.close(); f_int.close(); f_nex.close(); f_dup.close(); f_org.close()

    summary = (
        f"input gt           : {args.gt}\n"
        f"input bed          : {args.bed}\n"
        f"bed normalized     : {bed_stats['raw']} raw -> {bed_stats['kept']} unified "
        f"(overlap {bed_stats['overlap']}, book-ended {bed_stats['bookended']})\n"
        f"normalized bed out : {norm_path}\n"
        f"cnv types kept     : {sorted(allowed)}\n"
        f"exon reportability : {'ON ('+args.exon_bed+')' if exon_idx is not None else 'OFF'}\n"
        f"output dir         : {out}\n"
        f"gt events (raw)    : {len(gt)}\n"
        f"  type-excluded    : {len(gt_type_dropped)}\n"
        f"  entering bedify  : {n_total}\n"
        f"kept (bedified)    : {n_kept}  (reportable truth used by ALL metrics)\n"
        f"  start snapped    : {n_s}\n"
        f"  end   snapped    : {n_e}\n"
        f"dropped out-of-cov : {n_ooc}  (incl. chr-not-in-bed: {n_nochr})\n"
        f"dropped intronic   : {n_int}  (snapped into a capture gap)\n"
        f"dropped non-exonic : {n_nex}  (in capture, off every canonical exon)\n"
        f"collapsed duplicate: {n_dup}  (distinct truth events snapped onto identical "
        f"coords; collapsed so the recall denominator counts events, not rows)\n"
    )
    with open(os.path.join(out, "summary.bedify.txt"), "w") as f:
        f.write(summary)
    sys.stdout.write(summary)


if __name__ == "__main__":
    main()
