#!/usr/bin/env python3
"""Unit tests for cnvbench: BED normalization + gene-model geometry.

Locks in the trickiest, most failure-prone behavior:
  * interval merge robustness (nested / unsorted / book-ended)
  * strand-correct exon-rank windows (the +/- strand geometry)
  * the two crash regressions (R1: gene span wider than exons; R2: gaps in
    exon numbering)

Zero third-party deps. Run either way:
    python tests/test_cnvbench.py     # plain-assert runner, prints per-test
    pytest tests/test_cnvbench.py     # if pytest happens to be installed
"""
import os
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "cnvbench"))

import common as C                 # noqa: E402
from gene_model import GeneModel   # noqa: E402
from evaluate_overlap import overlap_pct  # noqa: E402


def _write(path, text):
    with open(path, "w") as f:
        f.write(text)


def _tmp(*files):
    d = tempfile.mkdtemp(prefix="cnvtest_")
    return [os.path.join(d, name) for name in files]


# --------------------------------------------------------------------------
# BED normalization / merge_intervals
# --------------------------------------------------------------------------
def test_merge_simple_overlap():
    merged, n_ov, n_bk = C.merge_intervals([(1, 10), (5, 20)])
    assert merged == [(1, 20)], merged
    assert (n_ov, n_bk) == (1, 0)


def test_merge_nested_interval():
    # The classic "compare to previous row" failure: [30,40] is nested in
    # [1,100] but does not touch [10,20]. cummax must still absorb it.
    merged, n_ov, n_bk = C.merge_intervals([(1, 100), (10, 20), (30, 40)])
    assert merged == [(1, 100)], merged
    assert n_ov == 2


def test_merge_unsorted_input():
    merged, _, _ = C.merge_intervals([(30, 40), (1, 100), (10, 20)])
    assert merged == [(1, 100)], merged


def test_merge_bookended_vs_gap():
    merged, n_ov, n_bk = C.merge_intervals([(1, 10), (10, 20), (25, 30)])
    assert merged == [(1, 20), (25, 30)], merged
    assert (n_ov, n_bk) == (0, 1)


def test_merge_empty():
    assert C.merge_intervals([]) == ([], 0, 0)


def test_normalize_bed_unifies_and_counts():
    (bed,) = _tmp("ov.bed")
    _write(bed, "chr1\t1\t100\nchr1\t10\t20\nchr1\t30\t40\nchr2\t5\t8\n")
    merged, stats = C.normalize_bed_by_chr(bed, warn=False)
    # BED is read 0-based half-open, so bed start 1 -> 1-based inclusive 2.
    assert merged["chr1"] == ([2], [100]), merged["chr1"]
    assert merged["chr2"] == ([6], [8])
    assert stats["raw"] == 4 and stats["kept"] == 2
    assert stats["overlap"] == 2 and stats["bookended"] == 0
    assert stats["chrs_affected"] == ["chr1"]


def test_normalize_bed_disjoint_is_identity():
    (bed,) = _tmp("clean.bed")
    _write(bed, "chr1\t1\t10\nchr1\t20\t30\n")
    merged, stats = C.normalize_bed_by_chr(bed, warn=False)
    # bed starts 1 and 20 -> 1-based inclusive starts 2 and 21
    assert merged["chr1"] == ([2, 21], [10, 30])
    assert stats["overlap"] == 0 and stats["bookended"] == 0
    assert stats["chrs_affected"] == []


# --------------------------------------------------------------------------
# gene-model geometry
# --------------------------------------------------------------------------
def _model(genes_text, exons_text):
    g, e = _tmp("g.bed", "e.bed")
    _write(g, genes_text)
    _write(e, exons_text)
    return GeneModel(g, e)


def test_plus_strand_locus_and_window():
    genes = "chr1\t1000\t5000\tGENEP\t+\tNM_P\n"
    exons = ("chr1\t1000\t1100\tGENEP\t+\tNM_P\t1\t5\n"
             "chr1\t1500\t1600\tGENEP\t+\tNM_P\t2\t5\n"
             "chr1\t2000\t2100\tGENEP\t+\tNM_P\t3\t5\n"
             "chr1\t3000\t3100\tGENEP\t+\tNM_P\t4\t5\n"
             "chr1\t4800\t5000\tGENEP\t+\tNM_P\t5\t5\n")
    gm = _model(genes, exons)
    g = gm.genes[("GENEP", "chr1")]
    assert gm.locus(g, 1550) == ("exon", 2)              # inside exon 2 (1501..1600)
    assert gm.window(g, ("exon", 2), 2) == (1001, 3100)  # ranks 1..4 genomic span


def test_minus_strand_window_is_strand_correct():
    # rank 1 sits at the HIGHEST genomic coordinate on the minus strand.
    genes = "chr7\t8000\t12000\tGENEM\t-\tNM_M\n"
    exons = ("chr7\t8000\t8200\tGENEM\t-\tNM_M\t5\t5\n"
             "chr7\t9000\t9200\tGENEM\t-\tNM_M\t4\t5\n"
             "chr7\t10000\t10200\tGENEM\t-\tNM_M\t3\t5\n"
             "chr7\t11000\t11200\tGENEM\t-\tNM_M\t2\t5\n"
             "chr7\t11800\t12000\tGENEM\t-\tNM_M\t1\t5\n")
    gm = _model(genes, exons)
    g = gm.genes[("GENEM", "chr7")]
    assert gm.locus(g, 11100) == ("exon", 2)              # 11001..11200 is rank 2
    assert gm.window(g, ("exon", 2), 2) == (9001, 12000)  # ranks 1..4 min/max


def test_intron_locus_both_strands():
    genes = "chr1\t1000\t5000\tGENEP\t+\tNM_P\n"
    exons = ("chr1\t1000\t1100\tGENEP\t+\tNM_P\t1\t3\n"
             "chr1\t2000\t2100\tGENEP\t+\tNM_P\t2\t3\n"
             "chr1\t3000\t3100\tGENEP\t+\tNM_P\t3\t3\n")
    gm = _model(genes, exons)
    g = gm.genes[("GENEP", "chr1")]
    assert gm.locus(g, 1500) == ("intron", 1)   # between exon 1 and 2


def test_R1_genespan_wider_than_exons_no_crash():
    # Regression: previously crashed with TypeError: min(None, None).
    genes = "chrX\t999\t5000\tGBAD\t+\tNM_BAD\n"        # span 1000..5000
    exons = "chrX\t1999\t3000\tGBAD\t+\tNM_BAD\t1\t1\n"  # only exon 2000..3000
    gm = _model(genes, exons)
    g = gm.genes[("GBAD", "chrX")]
    loc = gm.locus(g, 1500)                # before the only exon
    assert loc == ("exon", 1), loc
    lo, hi = gm.window(g, loc, 2)
    assert lo <= hi


def test_R2_noncontiguous_ranks_no_crash():
    # Regression: previously crashed with KeyError on the missing rank 3.
    genes = "chrY\t999\t4100\tGSKIP\t+\tNM_SKIP\n"
    exons = ("chrY\t999\t1100\tGSKIP\t+\tNM_SKIP\t1\t4\n"
             "chrY\t1999\t2100\tGSKIP\t+\tNM_SKIP\t2\t4\n"
             "chrY\t3999\t4100\tGSKIP\t+\tNM_SKIP\t4\t4\n")  # rank 3 absent
    gm = _model(genes, exons)
    g = gm.genes[("GSKIP", "chrY")]
    lo, hi = gm.window(g, ("exon", 1), 2)  # window reaches across the missing rank
    assert lo <= hi


def test_overlaps_exon():
    genes = "chr1\t1000\t2000\tG\t+\tNM\n"
    exons = "chr1\t1000\t1100\tG\t+\tNM\t1\t1\n"
    gm = _model(genes, exons)
    assert gm.overlaps_exon("chr1", 1050, 1060) is True
    assert gm.overlaps_exon("chr1", 1200, 1300) is False
    assert gm.overlaps_exon("chrZ", 1, 100) is False


# --------------------------------------------------------------------------
# shared exon reportability (common.load_exon_index / overlaps_exon) — the
# SINGLE gate all three metric families now use. BED is 0-based half-open, so
# "chr1 1000 1100" => exon 1001..1100 (1-based inclusive).
# --------------------------------------------------------------------------
def test_common_overlaps_exon_basic():
    (eb,) = _tmp("ex.bed")
    _write(eb, "chr1\t1000\t1100\tG\t+\tNM\t1\t1\n")
    idx = C.load_exon_index(eb)
    assert C.overlaps_exon(idx, "chr1", 1050, 1060) is True   # inside 1001..1100
    assert C.overlaps_exon(idx, "chr1", 900, 1001) is True    # just touches start
    assert C.overlaps_exon(idx, "chr1", 1101, 1200) is False  # just past end
    assert C.overlaps_exon(idx, "chrZ", 1, 100) is False      # unknown chr


def test_common_overlaps_exon_matches_genemodel():
    # The merged-disjoint index must give the SAME boolean as the raw per-gene
    # GeneModel.overlaps_exon, including across overlapping exons of two genes.
    genes = "chr1\t1000\t3000\tG\t+\tNM\n"
    exons = ("chr1\t1000\t1100\tG\t+\tNM\t1\t3\n"
             "chr1\t1050\t1200\tG2\t-\tNM2\t1\t1\n"   # overlaps the first exon
             "chr1\t2000\t2100\tG\t+\tNM\t2\t3\n")
    g, e = _tmp("g2.bed", "e2.bed")
    _write(g, genes + "chr1\t1040\t1200\tG2\t-\tNM2\n")
    _write(e, exons)
    gm = GeneModel(g, e)
    idx = C.load_exon_index(e)
    for s, en in [(1050, 1060), (1150, 1160), (1300, 1400), (2050, 2050), (999, 1000)]:
        assert C.overlaps_exon(idx, "chr1", s, en) == gm.overlaps_exon("chr1", s, en), (s, en)


def test_split_reportable():
    (eb,) = _tmp("ex2.bed")
    _write(eb, "chr1\t1000\t1100\tG\t+\tNM\t1\t1\n")
    idx = C.load_exon_index(eb)
    rows = [
        {"chr": "chr1", "start": 1050, "end": 1060, "cnv": "gain", "cn": "3", "id": "a"},  # on exon
        {"chr": "chr1", "start": 5000, "end": 6000, "cnv": "loss", "cn": "1", "id": "b"},  # off exon
    ]
    rep, non = C.split_reportable(rows, idx)
    assert [r["id"] for r in rep] == ["a"]
    assert [r["id"] for r in non] == ["b"]


# --------------------------------------------------------------------------
# overlap_pct (reciprocal-overlap fraction, 1-based inclusive)
# --------------------------------------------------------------------------
def test_overlap_identical():
    assert overlap_pct(1000, 2000, 1000, 2000) == 1.0


def test_overlap_disjoint_is_zero():
    assert overlap_pct(1000, 2000, 2001, 3000) == 0.0   # book-ended, no shared base
    assert overlap_pct(1000, 2000, 5000, 6000) == 0.0


def test_overlap_nested_small_in_large_scores_low():
    # 201 shared bases / 1001 union span -> reciprocal metric stays low even
    # though the small interval is fully contained.
    p = overlap_pct(1000, 2000, 1400, 1600)
    assert abs(p - 201 / 1001) < 1e-9, p
    assert p < 0.5


def test_overlap_half():
    # inter = 1500..2000 = 501 ; span = 1000..2000 = 1001
    p = overlap_pct(1000, 2000, 1500, 2000)
    assert abs(p - 501 / 1001) < 1e-9, p


def test_overlap_symmetric():
    assert overlap_pct(1000, 2000, 1500, 2500) == overlap_pct(1500, 2500, 1000, 2000)


def _run_all():
    tests = [v for k, v in sorted(globals().items())
             if k.startswith("test_") and callable(v)]
    failed = 0
    for fn in tests:
        try:
            fn()
            print(f"  ok   {fn.__name__}")
        except Exception as exc:  # noqa: BLE001
            failed += 1
            print(f"  FAIL {fn.__name__}: {type(exc).__name__}: {exc}")
    print(f"\n{len(tests) - failed}/{len(tests)} passed")
    return failed


# --------------------------------------------------------------------------
# chromosome-name normalisation + disjoint-contig guard (added 2026-11-06)
# --------------------------------------------------------------------------
def test_norm_chr_accepts_both_naming_schemes():
    assert C.norm_chr("1") == C.norm_chr("chr1") == C.norm_chr("CHR1") == "chr1"
    assert C.norm_chr("X") == C.norm_chr("chrX") == C.norm_chr("chrx") == "chrX"
    assert C.norm_chr("MT") == C.norm_chr("chrM") == "chrM"
    assert C.norm_chr("GL000195.1") == "chrGL000195.1"


def test_load_events_normalises_chr():
    (ev,) = _tmp("ev.tsv")
    _write(ev, "1\t100\t200\tloss\t1\tS1\nchr2\t300\t400\tgain\t3\tS1\n")
    rows = C.load_events(ev)
    assert [r["chr"] for r in rows] == ["chr1", "chr2"]


def test_assert_chr_overlap_passes_after_normalisation():
    truth = [{"chr": C.norm_chr("chr1")}]
    inp = [{"chr": C.norm_chr("1")}]
    C.assert_chr_overlap(truth, inp)        # must NOT raise


def test_assert_chr_overlap_dies_on_disjoint_contigs():
    import pytest
    truth = [{"chr": "chr1"}]
    inp = [{"chr": "chrUn_XYZ"}]
    with pytest.raises(SystemExit):
        C.assert_chr_overlap(truth, inp)


# --------------------------------------------------------------------------
# one-to-one matching (added 2026-11-06)
#
# These guard the property the whole benchmark rests on: a caller must not be
# able to raise its precision by emitting the same correct event more than once.
# --------------------------------------------------------------------------
def test_matching_is_one_to_one():
    # three calls all eligible for the single truth 0
    pair = C.max_matching([[0], [0], [0]], 1)
    assigned = [p for p in pair if p is not None]
    assert len(assigned) == 1, pair
    assert assigned[0] == 0


def test_matching_only_uses_declared_candidates():
    pair = C.max_matching([[1], [0, 1], []], 2)
    assert pair[0] == 1
    assert pair[1] == 0
    assert pair[2] is None


def test_matching_maximises_cardinality_despite_greedy_order():
    # Greedy in index order would give call 0 -> truth 0 and strand call 1.
    # Augmenting paths must re-home call 0 so both get matched.
    pair = C.max_matching([[0, 1], [0]], 2)
    assert pair[0] == 1 and pair[1] == 0, pair


def test_matching_handles_empty_sides():
    assert C.max_matching([], 3) == []
    assert C.max_matching([[], []], 0) == [None, None]


def test_matching_is_iterative_not_recursive():
    # The recursive form blew the stack around n=2000; this must not raise.
    # Must be ALL-TO-ALL: that is the only shape whose augmenting paths get deep.
    # With a handful of shared truths the path never exceeds depth ~4 and the
    # recursive form passes too, so the test proves nothing.
    # n just over CPython's default recursion limit (1000): deep enough that
    # the recursive form overflows, small enough to keep the suite fast.
    n = 1100
    cands = [list(range(n)) for _ in range(n)]
    pair = C.max_matching(cands, n)
    assert sum(1 for p in pair if p is not None) == n


def test_matching_matches_bruteforce_on_small_random_cases():
    import random
    random.seed(20261106)

    def brute_max(cands, nt):
        best = 0
        def rec(i, used):
            nonlocal best
            if i == len(cands):
                best = max(best, len(used))
                return
            rec(i + 1, used)                       # leave call i unmatched
            for t in cands[i]:
                if t not in used:
                    rec(i + 1, used | {t})
        rec(0, frozenset())
        return best

    for _ in range(120):
        ni = random.randint(0, 6)
        nt = random.randint(0, 6)
        cands = [random.sample(range(nt), random.randint(0, nt)) for _ in range(ni)]
        pair = C.max_matching(cands, nt)
        got = [p for p in pair if p is not None]
        assert len(got) == len(set(got)), (cands, pair)          # one-to-one
        assert all(pair[i] in cands[i]
                   for i in range(ni) if pair[i] is not None)    # legal
        assert len(got) == brute_max(cands, nt), (cands, nt, pair)


# --------------------------------------------------------------------------
# window self-inclusiveness (added 2026-11-06)
#
# When the gene span is wider than the exon union, locus() falls back to a
# terminal exon whose +/-tol window can sit entirely to one side of the query
# breakpoint -- which made match() non-reflexive: a truth event failed to match
# a byte-identical call.
# --------------------------------------------------------------------------
def test_window_always_contains_its_own_breakpoint():
    genes = "chr1\t500\t11000\tGW\t+\tNM_W\n"
    exons = "".join(
        f"chr1\t{1000 + i * 1000}\t{1100 + i * 1000}\tGW\t+\tNM_W\t{i + 1}\t10\n"
        for i in range(10)
    )
    gm = _model(genes, exons)
    g = gm.genes[("GW", "chr1")]
    bad = []
    for pos in range(g.gstart, g.gend + 1, 7):
        lo, hi = gm.window(g, gm.locus(g, pos), 2, pos=pos)
        if not (lo <= pos <= hi):
            bad.append(pos)
    assert not bad, f"{len(bad)} positions excluded from their own window, e.g. {bad[:5]}"


def test_window_without_pos_is_unchanged_when_span_equals_exon_extent():
    # examples/-style gene where span == exon extent: pos= must be a no-op
    genes = "chr1\t1000\t5000\tGX\t+\tNM_X\n"
    exons = ("chr1\t1000\t1100\tGX\t+\tNM_X\t1\t3\n"
             "chr1\t2000\t2100\tGX\t+\tNM_X\t2\t3\n"
             "chr1\t4900\t5000\tGX\t+\tNM_X\t3\t3\n")
    gm = _model(genes, exons)
    g = gm.genes[("GX", "chr1")]
    for pos in (1050, 2050, 4950, 1500, 3000):
        loc = gm.locus(g, pos)
        assert gm.window(g, loc, 2) == gm.window(g, loc, 2, pos=pos)


def test_exons_of_a_second_transcript_are_ignored():
    # Same symbol, two transcripts: only the gene row's transcript may contribute,
    # otherwise exons_by_rank is last-write-wins and depends on BED row order.
    genes = "chr1\t500\t11000\tGY\t+\tNM_MAIN\n"
    exons = ("chr1\t1000\t1100\tGY\t+\tNM_MAIN\t1\t2\n"
             "chr1\t2000\t2100\tGY\t+\tNM_MAIN\t2\t2\n"
             "chr1\t8000\t8100\tGY\t+\tNM_ALT\t1\t2\n"
             "chr1\t9000\t9100\tGY\t+\tNM_ALT\t2\t2\n")
    gm = _model(genes, exons)
    g = gm.genes[("GY", "chr1")]
    assert g.exons_by_rank == {1: (1001, 1100), 2: (2001, 2100)}, g.exons_by_rank



def test_collapse_equivalent_removes_indistinguishable_rows():
    # Two truth rows 4 bp apart are one event as far as a +/-50 bp rule can see.
    # Counting both would let a caller gain recall by emitting its call twice.
    rows = [{"chr": "chr1", "start": 1005, "end": 1990, "cnv": "gain"},
            {"chr": "chr1", "start": 1001, "end": 1990, "cnv": "gain"},
            {"chr": "chr1", "start": 9000, "end": 9500, "cnv": "gain"},
            {"chr": "chr1", "start": 1005, "end": 1990, "cnv": "loss"}]
    eq = lambda a, b: (a["chr"] == b["chr"] and a["cnv"] == b["cnv"]
                       and abs(a["start"] - b["start"]) < 50
                       and abs(a["end"] - b["end"]) < 50)
    kept, n = C.collapse_equivalent(rows, eq)
    assert n == 1, kept
    assert len(kept) == 3
    # a different type at the same place is NOT collapsed
    assert any(r["cnv"] == "loss" for r in kept)


def test_collapse_equivalent_keeps_distinct_rows():
    rows = [{"chr": "chr1", "start": 1, "end": 100, "cnv": "gain"},
            {"chr": "chr1", "start": 5000, "end": 5100, "cnv": "gain"},
            {"chr": "chr2", "start": 1, "end": 100, "cnv": "gain"}]
    eq = lambda a, b: (a["chr"] == b["chr"] and a["cnv"] == b["cnv"]
                       and abs(a["start"] - b["start"]) < 50
                       and abs(a["end"] - b["end"]) < 50)
    kept, n = C.collapse_equivalent(rows, eq)
    assert n == 0 and len(kept) == 3


def test_fmt_metric_distinguishes_zero_from_undefined():
    assert C.fmt_metric(0.0) == "0.0000"
    assert C.fmt_metric(float("nan")) == "NA"
    assert C.fmt_metric(1.0) == "1.0000"


# --------------------------------------------------------------------------
#
#
# --------------------------------------------------------------------------
import re as _re
import subprocess as _sp

_CB = os.path.join(HERE, "..", "cnvbench")

_BED = "chr1\t0\t1000\nchr1\t5000\t6000\nchr1\t20000\t21000\nchr2\t20000\t21000\n"
_GT = ("chr1\t500\t15000\tgain\t3\tS\n"
       "chr1\t30000\t40000\tloss\t1\tS\n"
       "chr2\t7000\t22000\tgain\t3\tS\n"
       "chr2\t8000\t21500\tgain\t4\tS\n")


_EXONS = "chr1\t100\t900\tG1\t+\tNM1\t1\t1\nchr2\t20100\t20900\tG2\t+\tNM2\t1\t1\n"


def _bedify(d, exons=False):
    gt, bed = os.path.join(d, "gt.tsv"), os.path.join(d, "cap.bed")
    _write(gt, _GT)
    _write(bed, _BED)
    out = os.path.join(d, "gt_bedified")
    cmd = [sys.executable, os.path.join(_CB, "bedify.py"), "--gt", gt,
           "--bed", bed, "--out-dir", out, "--cnv-types", "gain,loss"]
    if exons:
        ex = os.path.join(d, "exons.bed")
        _write(ex, _EXONS)
        cmd += ["--exon-bed", ex]
    p = _sp.run(cmd, capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    return gt, out


def _overlap(d, calls, raw=True, origin=None, exons=False, raw_path=None):
    gt, bdir = _bedify(d, exons)
    if raw_path is not None:
        gt = raw_path
    inp = os.path.join(d, "calls.tsv")
    _write(inp, "".join("\t".join(map(str, c)) + "\n" for c in calls))
    out = os.path.join(d, "eval_overlap")
    cmd = [sys.executable, os.path.join(_CB, "evaluate_overlap.py"),
           "--truth", os.path.join(bdir, "bedified.tsv"), "--input", inp,
           "--out-dir", out, "--min-overlap", "0.5", "--cnv-types", "gain,loss"]
    if raw:
        cmd += ["--raw-truth", gt]
    if origin is not None:
        cmd += ["--truth-origin", origin]
    if exons:
        cmd += ["--exon-bed", os.path.join(d, "exons.bed")]
    p = _sp.run(cmd, capture_output=True, text=True)
    return p, out


def _summary(out):
    txt = open(os.path.join(out, "summary.overlap.txt")).read()
    get = lambda pat: int(_re.search(pat + r"\s*:\s*(\d+)", txt).group(1))
    return {"TP": get(r"TP \(input-side\)"), "FP": get(r"FP \(input-side\)"),
            "FN": get(r"FN \(truth-side\)"), "truth": get(r"truth events"),
            "raw_only": get(r"TP via raw truth only"),
            "found_via_raw": get(r"truth found via raw truth only")}, txt


def test_bedify_writes_origin_of_every_kept_event():
    d = tempfile.mkdtemp(prefix="cnvtest_")
    _, out = _bedify(d)
    rows = [l.rstrip("\n").split("\t") for l in open(os.path.join(out, "bedified.origin.tsv"))
            if l.strip() and not l.startswith("#")]
    pairs = {(r[0], int(r[1]), int(r[2]), r[3], int(r[4]), int(r[5])) for r in rows}
    assert ("chr1", 500, 6000, "gain", 500, 15000) in pairs
    assert ("chr2", 20001, 21000, "gain", 7000, 22000) in pairs
    assert ("chr2", 20001, 21000, "gain", 8000, 21500) in pairs
    assert not any(r[0] == "chr1" and int(r[4]) == 30000 for r in rows)


def test_raw_match_only_is_tp_and_finds_the_bedified_event():
    d = tempfile.mkdtemp(prefix="cnvtest_")
    p, out = _overlap(d, [("chr1", 400, 15500, "gain", 3, "c")])   # vs raw 0.96, vs bedified 0.36
    assert p.returncode == 0, p.stderr
    s, _ = _summary(out)
    assert (s["TP"], s["FP"], s["raw_only"]) == (1, 0, 1), s
    assert s["found_via_raw"] == 1, s
    assert s["FN"] == s["truth"] - 1, s


def test_bedified_match_only_is_still_tp():
    d = tempfile.mkdtemp(prefix="cnvtest_")
    p, out = _overlap(d, [("chr1", 500, 6000, "gain", 3, "c")])    # vs raw 0.38
    assert p.returncode == 0, p.stderr
    s, _ = _summary(out)
    assert (s["TP"], s["FP"], s["raw_only"], s["found_via_raw"]) == (1, 0, 0, 0), s


def test_row_matching_neither_truth_is_fp():
    d = tempfile.mkdtemp(prefix="cnvtest_")
    p, out = _overlap(d, [("chr1", 20100, 20200, "loss", 1, "c")])
    assert p.returncode == 0, p.stderr
    s, _ = _summary(out)
    assert (s["TP"], s["FP"], s["FN"]) == (0, 1, s["truth"]), s


def test_row_matching_raw_event_outside_capture_is_fp():
    d = tempfile.mkdtemp(prefix="cnvtest_")
    p, out = _overlap(d, [("chr1", 30000, 40000, "loss", 1, "c")])
    assert p.returncode == 0, p.stderr
    s, _ = _summary(out)
    assert (s["TP"], s["FP"], s["FN"], s["raw_only"]) == (0, 1, s["truth"], 0), s


def test_each_row_earns_at_most_one_tp():
    d = tempfile.mkdtemp(prefix="cnvtest_")
    p, out = _overlap(d, [("chr2", 9000, 21000, "gain", 3, "c")])
    assert p.returncode == 0, p.stderr
    s, _ = _summary(out)
    assert (s["TP"], s["FP"]) == (1, 0), s


def test_rows_are_counted_not_truth_events():
    d = tempfile.mkdtemp(prefix="cnvtest_")
    p, out = _overlap(d, [("chr1", 500, 6000, "gain", 3, "a"),
                          ("chr1", 450, 6000, "gain", 3, "b")])
    assert p.returncode == 0, p.stderr
    s, _ = _summary(out)
    assert (s["TP"], s["FP"], s["FN"]) == (2, 0, s["truth"] - 1), s


def test_default_mode_ignores_raw_truth():
    d = tempfile.mkdtemp(prefix="cnvtest_")
    p, out = _overlap(d, [("chr1", 400, 15500, "gain", 3, "c")], raw=False)
    assert p.returncode == 0, p.stderr
    txt = open(os.path.join(out, "summary.overlap.txt")).read()
    assert _re.search(r"TP \(input-side\)\s*:\s*0", txt), txt
    assert _re.search(r"FP \(input-side\)\s*:\s*1", txt), txt


def test_off_exon_row_is_record_only_in_raw_mode():
    d = tempfile.mkdtemp(prefix="cnvtest_")
    p, out = _overlap(d, [("chr1", 30000, 40000, "loss", 1, "c")], exons=True)
    assert p.returncode == 0, p.stderr
    s, txt = _summary(out)
    assert (s["TP"], s["FP"]) == (0, 0), s
    assert _re.search(r"record-only/non-exonic:\s*1\)", txt), txt


def test_off_exon_row_matching_bedified_truth_is_record_only():
    d = tempfile.mkdtemp(prefix="cnvtest_")
    p, out = _overlap(d, [("chr1", 901, 6000, "gain", 3, "c")], exons=True)
    assert p.returncode == 0, p.stderr
    s, txt = _summary(out)
    assert (s["TP"], s["FP"], s["FN"]) == (0, 0, s["truth"]), s
    assert _re.search(r"record-only/non-exonic:\s*1\)", txt), txt


def test_off_exon_row_matching_nothing_is_record_only():
    d = tempfile.mkdtemp(prefix="cnvtest_")
    p, out = _overlap(d, [("chr1", 50000, 51000, "gain", 3, "c")], exons=True)
    assert p.returncode == 0, p.stderr
    s, txt = _summary(out)
    assert (s["TP"], s["FP"]) == (0, 0), s
    assert _re.search(r"record-only/non-exonic:\s*1\)", txt), txt
    assert _re.search(r"precision \(ALL\)\s*:\s*0\.0000", txt), txt


def test_default_mode_keeps_off_exon_rows_record_only():
    d = tempfile.mkdtemp(prefix="cnvtest_")
    p, out = _overlap(d, [("chr1", 30000, 40000, "loss", 1, "c")], raw=False, exons=True)
    assert p.returncode == 0, p.stderr
    txt = open(os.path.join(out, "summary.overlap.txt")).read()
    assert _re.search(r"record-only/non-exonic:\s*1\)", txt), txt


def test_origin_that_does_not_cover_the_truth_fails_loudly():
    d = tempfile.mkdtemp(prefix="cnvtest_")
    stale = os.path.join(d, "stale_origin.tsv")
    _write(stale, "#chr\tstart\tend\tcnv\traw_start\traw_end\tcn\tid\n"
                  "chr1\t500\t6000\tgain\t500\t15000\t3\tS\n")
    p, _ = _overlap(d, [("chr1", 400, 15500, "gain", 3, "c")], origin=stale)
    assert p.returncode != 0
    assert "does not match --truth" in p.stderr, p.stderr


def test_raw_truth_other_than_the_bedified_source_fails_loudly():
    d = tempfile.mkdtemp(prefix="cnvtest_")
    other = os.path.join(d, "other_gt.tsv")
    _write(other, "chr1\t500\t15000\tgain\t3\tS\n")
    p, _ = _overlap(d, [("chr1", 400, 15500, "gain", 3, "c")], raw_path=other)
    assert p.returncode != 0
    assert "not in --raw-truth" in p.stderr, p.stderr


def test_single_type_scope_checks_chromosome_names_across_all_types():
    d = tempfile.mkdtemp(prefix="cnvtest_")
    gt, bdir = _bedify(d)
    inp = os.path.join(d, "calls.tsv")
    _write(inp, "chrM\t1\t16000\tgain\tNA\tc\nchr1\t30000\t40000\tloss\t1\tc\n")
    out = os.path.join(d, "eval_overlap")
    p = _sp.run([sys.executable, os.path.join(_CB, "evaluate_overlap.py"),
                 "--truth", os.path.join(bdir, "bedified.tsv"), "--input", inp,
                 "--out-dir", out, "--min-overlap", "0.5", "--cnv-types", "gain",
                 "--raw-truth", gt], capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    s, _ = _summary(out)
    assert (s["TP"], s["FP"]) == (0, 1), s


def test_raw_truth_without_origin_file_fails_loudly():
    d = tempfile.mkdtemp(prefix="cnvtest_")
    p, _ = _overlap(d, [("chr1", 400, 15500, "gain", 3, "c")],
                    origin=os.path.join(d, "no_such_origin.tsv"))
    assert p.returncode != 0
    assert "origin file not found" in p.stderr.lower(), p.stderr


if __name__ == "__main__":
    sys.exit(1 if _run_all() else 0)
