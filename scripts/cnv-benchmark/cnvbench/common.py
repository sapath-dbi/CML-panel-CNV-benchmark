"""Shared IO + validation for the CNV benchmark.

Event files (ground truth / caller input): TSV, NO header, exactly 6 columns
    chr  start  end  cnv  cn  id
BED files: TSV, NO header, >=3 columns (chr start end ...); extra cols ignored.

Coordinates are treated as 1-based inclusive for event files (as emitted by
dragenCNVreader from VCF POS) and matched with closed-interval semantics.
"""
import sys
from bisect import bisect_right
from collections import defaultdict
from pathlib import Path

CANONICAL_TYPES = ("gain", "loss", "cn-LOH", "LOH")


def norm_chr(c):
    """Canonicalise a chromosome name so files from different tools compare.

    Accepts '1', 'chr1', 'CHR1', 'MT', 'chrM' ... and returns the UCSC form
    ('chr1', 'chrX', 'chrM'). Without this, a caller emitting '1' against a
    'chr1' truth silently scores 0 precision / 0 recall with no error at all.
    Unknown contigs keep their name but still get a single 'chr' prefix, so the
    mapping stays one-to-one.
    """
    c = c.strip()
    if c[:3].lower() == "chr":
        c = c[3:]
    if c.upper() in ("MT", "M"):
        c = "M"
    elif c.upper() in ("X", "Y"):
        c = c.upper()
    return "chr" + c


def assert_chr_overlap(truth, inp, tag_t="truth", tag_i="input"):
    """Abort if the two event sets share no chromosome at all.

    A disjoint naming scheme produces 'everything is FP and FN' with perfectly
    normal-looking output, which reads as 'this caller is terrible'. Fail loudly
    instead. Called after norm_chr, so this only fires on a genuine mismatch
    (e.g. a different assembly or contig set).
    """
    ct = {r["chr"] for r in truth}
    ci = {r["chr"] for r in inp}
    if ct and ci and not (ct & ci):
        nl = chr(10)
        die(f"{tag_t} and {tag_i} share no chromosome names." + nl
            + f"  {tag_t}: {sorted(ct)[:10]}" + nl
            + f"  {tag_i}: {sorted(ci)[:10]}" + nl
            + "Different reference build or contig set?")


def die(msg):
    sys.stderr.write(f"[cnvbench] ERROR: {msg}\n")
    sys.exit(1)


def validate_event_file(path, tag="event file", allow_empty=False):
    p = Path(path)
    if not p.is_file():
        die(f"{tag} not found: {path}")
    with p.open(encoding="utf-8-sig") as fh:
        first = fh.readline()
    if not first.strip():
        if allow_empty:
            # A caller that legitimately made zero calls is a real, scoreable
            # result (precision undefined, recall 0). Aborting forced the user to
            # hand-edit a row in, which is its own hazard.
            return
        die(f"{tag} empty: {path}")
    cols = first.rstrip("\n").split("\t")
    if len(cols) != 6:
        die(f"{tag} {path}: expected 6 TAB cols (chr start end cnv cn id), got {len(cols)}")
    try:
        int(cols[1]); int(cols[2])
    except ValueError:
        die(f"{tag} {path}: cols 2/3 of first line not integer — header present? "
            f"Files MUST have no header. Got: {cols}")


def validate_bed_file(path):
    p = Path(path)
    if not p.is_file():
        die(f"bed file not found: {path}")
    with p.open(encoding="utf-8-sig") as fh:
        first = fh.readline()
    if not first.strip():
        die(f"bed file empty: {path}")
    cols = first.rstrip("\n").split("\t")
    if len(cols) < 3:
        die(f"bed file {path}: expected >=3 TAB cols, got {len(cols)}")
    try:
        int(cols[1]); int(cols[2])
    except ValueError:
        die(f"bed file {path}: cols 2/3 of first line not integer — header present? Got: {cols[:3]}")


def load_events(path, tag="event file", allow_empty=False):
    validate_event_file(path, tag, allow_empty=allow_empty)
    rows = []
    with open(path, encoding="utf-8-sig") as fh:
        for ln, line in enumerate(fh, 1):
            if not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) != 6:
                die(f"{tag} line {ln}: expected 6 cols, got {len(parts)}")
            c, s, e, cnv, cn, sid = parts
            try:
                s = int(s); e = int(e)
            except ValueError:
                die(f"{tag} line {ln}: start/end not int")
            if e < s:
                die(f"{tag} line {ln}: end < start")
            if s < 1:
                die(f"{tag} line {ln}: start={s} < 1. Event files are 1-based "
                    f"inclusive; a 0-based file would shift every breakpoint.")
            cnv = cnv.strip()
            if cnv not in CANONICAL_TYPES:
                die(f"{tag} line {ln}: unrecognised cnv type {cnv!r}. "
                    f"Must be one of {list(CANONICAL_TYPES)} (case-sensitive). "
                    f"An unrecognised value would be dropped as 'out of scope' "
                    f"and silently removed from the precision denominator.")
            rows.append({"chr": norm_chr(c), "start": s, "end": e,
                         "cnv": cnv, "cn": cn, "id": sid})
    if not rows and not allow_empty:
        die(f"{tag} has no data rows: {path}")
    # NOTE: caller output is deliberately NOT deduplicated here. How a tool
    # reports and merges its events is part of what is being benchmarked; we must
    # not clean it up on its behalf. Duplicate rows are instead prevented from
    # inflating precision by one-to-one matching in the evaluators (a truth can be
    # claimed by at most one call, so redundant rows become FPs). dedupe_events()
    # is applied only to bedified truth, where identical rows are an artefact of
    # OUR snapping, not of any caller.
    return rows


def dedupe_events(rows):
    """Collapse rows identical in (chr, start, end, cnv); return (kept, n_dropped).

    Without this, a caller that emits one row per transcript/segment for the same
    biological event scores one TP per row, so precision rises with output
    verbosity alone. Truth is deduped for the same reason: the recall denominator
    must count events, not rows (bedify snapping can make distinct truth events
    collapse onto identical coordinates).
    """
    seen = set()
    kept = []
    for r in rows:
        k = (r["chr"], r["start"], r["end"], r["cnv"])
        if k in seen:
            continue
        seen.add(k)
        kept.append(r)
    return kept, len(rows) - len(kept)


def collapse_equivalent(rows, equiv):
    """Collapse rows that the caller's own match rule cannot tell apart.

    `equiv(a, b)` returns True when a single call satisfying `a` would also
    satisfy `b`. Returns (kept, n_collapsed).

    Why: one-to-one matching stops duplicate CALLS from each banking a TP, but
    the mirror case is duplicate TRUTH. Two truth events a few bp apart are
    separate rows yet indistinguishable at +/-TOL (or above the overlap
    threshold, or with an identical gene profile), so one correct call can only
    ever claim one of them -- and a caller that emits the same event twice picks
    up the second for free. Measured: 1 correct row -> recall 0.50; the same row
    emitted twice -> recall 1.00. bedify only collapses byte-identical snapped
    coordinates, which does not cover this. Collapsing under the metric's own
    equivalence makes the recall denominator count what the metric can actually
    resolve, and removes the last way output verbosity buys score.
    """
    kept = []
    for r in rows:
        if any(equiv(r, k) for k in kept):
            continue
        kept.append(r)
    return kept, len(rows) - len(kept)


def max_matching(cands, n_truth):
    """One-to-one assignment of caller calls to truth events.

    `cands[i]` is the list of truth indices that call `i` is allowed to claim,
    given in preference order (best match first). Returns a list `pair` of length
    len(cands) where pair[i] is the truth index assigned to call i, or None.

    Why this exists: scoring each call independently lets several calls claim the
    SAME truth and each bank a TP, so a caller raises its precision simply by
    emitting the same event more than once, and TP + FN stops equalling the number
    of truth events (making the published recall non-recomputable from the
    published counts). With a one-to-one assignment, TP + FP == number of calls
    and TP + FN == number of truth events, so the three counts form a real
    confusion matrix. Note this does NOT merge or rewrite caller output -- how a
    tool reports its events is part of what is being benchmarked; redundant rows
    simply stop earning extra credit and become FPs.

    Cardinality is maximised with augmenting paths (Kuhn's algorithm), so no
    caller is penalised by an unlucky greedy order; preference order only decides
    between assignments of equal cardinality.

    Implemented ITERATIVELY on purpose: the natural recursive form blows the
    Python stack at roughly 2000 mutually-overlapping calls (measured), and real
    callers do emit thousands of events per sample.
    """
    taken = [None] * n_truth          # truth index -> call index

    for root in range(len(cands)):
        # Iterative augmenting-path search from `root`. `stack` holds frames of
        # (call index, iterator over its remaining candidate truths); `path`
        # records the (call, truth) edges taken to get here, so a success can be
        # applied by walking back along it.
        visited = set()
        stack = [(root, iter(cands[root]))]
        path = []
        while stack:
            i, it = stack[-1]
            advanced = False
            for t in it:
                if t in visited:
                    continue
                visited.add(t)
                if taken[t] is None:
                    # Free truth: apply this edge and every edge on the path.
                    path.append((i, t))
                    for ci, ti in path:
                        taken[ti] = ci
                    stack = []
                    advanced = True
                    break
                # Taken: try to re-home its current owner.
                path.append((i, t))
                stack.append((taken[t], iter(cands[taken[t]])))
                advanced = True
                break
            if not advanced:
                stack.pop()
                if path:
                    path.pop()

    pair = [None] * len(cands)
    for t, i in enumerate(taken):
        if i is not None:
            pair[i] = t
    return pair


def merge_intervals(intervals):
    """Merge ONE chromosome's [(start, end), ...] into sorted, non-overlapping
    intervals.

    Robust to *nesting*: an interval fully contained in an earlier, wider one is
    absorbed, because each row is compared against the running MAX end (cummax),
    never against the immediately-previous row's end. (Comparing only to the
    previous row is the classic bug: for [1,100],[10,20],[30,40] it would wrongly
    split [30,40] out of [1,100].)

    Returns (merged, n_overlap, n_bookended):
      merged       sorted list of (start, end)
      n_overlap    rows that strictly overlapped the running interval (s < end)
      n_bookended  rows that only touched it (s == end)
    """
    if not intervals:
        return [], 0, 0
    ivs = sorted(intervals)
    out = []
    cs, ce = ivs[0]
    n_overlap = n_book = 0
    for s, e in ivs[1:]:
        if s < ce:                      # strict overlap
            n_overlap += 1
            if e > ce:
                ce = e
        elif s == ce:                   # book-ended / touching
            n_book += 1
            if e > ce:
                ce = e
        else:                           # gap -> close current, open next
            out.append((cs, ce)); cs, ce = s, e
    out.append((cs, ce))
    return out, n_overlap, n_book


def normalize_bed_by_chr(bed_path, warn=True):
    """Load a BED and normalize it to non-overlapping intervals per chromosome.

    Returns (merged, stats):
      merged = {chr: ([sorted starts], [sorted ends])}
      stats  = {"raw", "kept", "overlap", "bookended", "chrs_affected"}

    If `warn` and any merging happened, a WARNING is written to stderr but the
    run CONTINUES with the unified BED (overlaps are a data-hygiene issue, not a
    fatal one).
    """
    validate_bed_file(bed_path)
    raw = defaultdict(list)
    n_raw = 0
    with open(bed_path, encoding="utf-8-sig") as fh:
        for ln, line in enumerate(fh, 1):
            if not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            try:
                # BED is 0-based half-open (UCSC); events are 1-based inclusive.
                # Same convention as load_exon_index -- both readers must agree.
                chrom, s, e = norm_chr(parts[0]), int(parts[1]) + 1, int(parts[2])
            except (IndexError, ValueError):
                die(f"bed line {ln}: cannot parse: {line.rstrip()}")
            if e < s:
                die(f"bed line {ln}: end < start")
            raw[chrom].append((s, e))
            n_raw += 1
    merged = {}
    n_kept = n_overlap = n_book = 0
    affected = []
    for chrom, ivs in raw.items():
        out, n_ov, n_bk = merge_intervals(ivs)
        if n_ov or n_bk:
            affected.append(chrom)
        n_overlap += n_ov; n_book += n_bk; n_kept += len(out)
        merged[chrom] = ([a for a, _ in out], [b for _, b in out])
    stats = {"raw": n_raw, "kept": n_kept, "overlap": n_overlap,
             "bookended": n_book, "chrs_affected": sorted(affected)}
    if warn and (n_overlap or n_book):
        shown = stats["chrs_affected"][:8]
        more = " ..." if len(affected) > 8 else ""
        sys.stderr.write(
            f"[cnvbench] WARNING: {bed_path}: BED was NOT disjoint -- merged "
            f"{n_overlap} overlapping + {n_book} book-ended interval(s) "
            f"({n_raw} raw -> {n_kept} unified) on {len(affected)} chrom(s): "
            f"{shown}{more}. Continuing with the normalized BED.\n")
    return merged, stats


def load_bed_merged_by_chr(bed_path, warn=True):
    """chr -> (sorted starts, sorted ends) for merged, non-overlapping intervals.

    Thin wrapper over normalize_bed_by_chr that drops the stats (kept for callers
    that only need the merged geometry). Still emits the overlap WARNING.
    """
    merged, _ = normalize_bed_by_chr(bed_path, warn=warn)
    return merged


# ---------------------------------------------------------------------------
# Exon reportability — the SINGLE shared definition used by every metric family
# (bedify pre-filters truth; evaluate / evaluate_overlap / evaluate_gene filter
# input) so the three benchmarks agree on what the assay can structurally see.
# "reportable" = the event overlaps >=1 canonical exon. Events lying entirely in
# introns/intergenic space are non-reportable (the assay's blind spot) and are
# excluded from TP/FP/FN by all three.
# ---------------------------------------------------------------------------
def load_exon_index(exon_bed):
    """Load an exon BED (>=3 cols, 0-based half-open UCSC) into MERGED disjoint
    intervals per chromosome, converted to 1-based inclusive to match event
    coordinates (BED 0-based start +1).

    Merging is safe here because reportability is a boolean any-overlap test, so
    a disjoint cover gives identical answers to the raw per-gene exon set while
    allowing an O(log n) bisect. chr -> ([sorted starts], [sorted ends]).
    """
    validate_bed_file(exon_bed)
    raw = defaultdict(list)
    with open(exon_bed) as fh:
        for ln, line in enumerate(fh, 1):
            if not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            try:
                chrom, s, e = norm_chr(parts[0]), int(parts[1]) + 1, int(parts[2])
            except (IndexError, ValueError):
                die(f"exon bed line {ln}: cannot parse: {line.rstrip()}")
            if e < s:
                continue
            raw[chrom].append((s, e))
    idx = {}
    for chrom, ivs in raw.items():
        merged, _, _ = merge_intervals(ivs)
        idx[chrom] = ([a for a, _ in merged], [b for _, b in merged])
    return idx


def overlaps_exon(idx, chrom, s, e):
    """True iff event [s,e] (1-based inclusive) overlaps any exon in `idx`."""
    se = idx.get(chrom)
    if not se:
        return False
    starts, ends = se
    i = bisect_right(starts, e) - 1
    return i >= 0 and ends[i] >= s


def split_reportable(rows, exon_idx):
    """Split event rows into (reportable, non_reportable) by exon overlap."""
    rep = [r for r in rows if overlaps_exon(exon_idx, r["chr"], r["start"], r["end"])]
    non = [r for r in rows if not overlaps_exon(exon_idx, r["chr"], r["start"], r["end"])]
    return rep, non


def parse_cnv_types(spec):
    """'gain,loss' -> {'gain','loss'}. Case-sensitive to match dragenCNVreader."""
    types = {t.strip() for t in spec.split(",") if t.strip()}
    if not types:
        die("--cnv-types resolved to empty set")
    unknown = types - set(CANONICAL_TYPES)
    if unknown:
        sys.stderr.write(f"[cnvbench] WARNING: unrecognized cnv types {sorted(unknown)} "
                         f"(canonical: {CANONICAL_TYPES}); kept anyway.\n")
    return types


def filter_by_type(rows, allowed):
    """Return (kept, dropped) split by membership of row['cnv'] in `allowed`."""
    kept = [r for r in rows if r["cnv"] in allowed]
    dropped = [r for r in rows if r["cnv"] not in allowed]
    return kept, dropped


def fmt_metric(x):
    """Format a metric, printing NA (not nan) when it is genuinely undefined.

    'nan' and 0 mean opposite things: 0 is a real score, NA means the
    denominator did not exist (e.g. a caller that emitted no calls at all, so
    precision has no denominator). Downstream averaging silently DROPS nan,
    which would quietly exclude the worst results; a literal NA cannot be
    mistaken for a number.
    """
    return "NA" if x != x else f"{x:.4f}"


def ev_line(r):
    return f'{r["chr"]}\t{r["start"]}\t{r["end"]}\t{r["cnv"]}\t{r["cn"]}\t{r["id"]}'
