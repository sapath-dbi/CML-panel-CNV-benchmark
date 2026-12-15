"""Gene model from RefSeq canonical gene-span + exon BEDs (0-based half-open).

Internally converts everything to 1-based inclusive to match event files
(chr start end cnv cn id, 1-based as emitted by dragenCNVreader).

Exposes the geometry the gene-level matcher needs:
  full_genes(chr, s, e)   -> set of gene symbols fully spanned by [s,e]
  cut_genes(chr, bp)      -> {symbol: Gene} whose span strictly contains bp
  locus(gene, pos)        -> ('exon', k) | ('intron', k)   (transcription rank)
  window(gene, locus, tol)-> (lo, hi) genomic tolerance interval, strand-aware
  overlaps_exon(chr, s, e)-> bool   (reportability test)
"""
from collections import defaultdict
from bisect import bisect_right


class Gene:
    __slots__ = ("symbol", "chr", "strand", "tx", "gstart", "gend",
                 "exons_by_rank", "exons_by_genomic", "n", "min_rank", "max_rank")

    def __init__(self, symbol, chrom, strand, tx, gstart, gend):
        self.symbol = symbol; self.chr = chrom; self.strand = strand; self.tx = tx
        self.gstart = gstart; self.gend = gend
        self.exons_by_rank = {}          # rank -> (estart, eend)  1-based incl
        self.exons_by_genomic = []        # sorted [(estart, eend, rank)]
        self.n = 0
        self.min_rank = self.max_rank = 0

    def finalize(self):
        self.exons_by_genomic = sorted(
            (s, e, r) for r, (s, e) in self.exons_by_rank.items())
        self.n = len(self.exons_by_rank)
        if self.exons_by_rank:
            self.min_rank = min(self.exons_by_rank)
            self.max_rank = max(self.exons_by_rank)


class GeneModel:
    def __init__(self, gene_bed, exon_bed):
        self.genes = {}                  # (symbol, chr) -> Gene
        self._by_chr_sorted = defaultdict(list)   # chr -> [(gstart, gend, key)]
        self._exon_iv = defaultdict(list)         # chr -> sorted [(estart, eend)]
        self._load_genes(gene_bed)
        self._load_exons(exon_bed)
        self._finalize()

    def _load_genes(self, path):
        import common as _C
        _C.validate_bed_file(path)
        n = 0
        with open(path, encoding="utf-8-sig") as fh:
            for line in fh:
                if not line.strip():
                    continue
                c, s, e, sym, strand, tx = line.rstrip("\n").split("\t")[:6]
                # Must use the SAME chromosome canonicalisation as common.load_events.
                # Otherwise an Ensembl-style gene BED ('1') is unreachable from a
                # 'chr1' event, every gene query comes back empty, and the set
                # comparisons in evaluate_gene degenerate to "any overlap matches"
                # -> gene-level precision/recall silently jump to 1.0.
                c = _C.norm_chr(c)
                gstart = int(s) + 1            # 0-based -> 1-based inclusive
                gend = int(e)
                key = (sym, c)
                if key in self.genes:
                    _C.die(f"gene bed {path}: duplicate gene row for {sym} on {c}. "
                           f"Exons are keyed on (symbol, chr), so a second row would "
                           f"silently overwrite the first. Filter the BED to one "
                           f"transcript per symbol.")
                self.genes[key] = Gene(sym, c, strand, tx, gstart, gend)
                n += 1
        if n == 0:
            _C.die(f"gene bed {path}: no gene rows loaded. An empty gene model makes "
                   f"every gene-level comparison trivially true (precision = recall = 1).")

    def _load_exons(self, path):
        import common as _C
        _C.validate_bed_file(path)
        with open(path, encoding="utf-8-sig") as fh:
            for line in fh:
                if not line.strip():
                    continue
                f = line.rstrip("\n").split("\t")
                c, s, e, sym, strand, tx, eno, tot = f[:8]
                c = _C.norm_chr(c)
                g = self.genes.get((sym, c))
                if g is None:
                    continue
                if tx != g.tx:
                    # Exons of a second transcript sharing this symbol would land in
                    # the same exons_by_rank and overwrite by rank, making the +/-N
                    # exon window depend on BED row order.
                    continue
                es = int(s) + 1; ee = int(e)
                if int(eno) in g.exons_by_rank:
                    _C.die(f"exon bed {path}: duplicate exon rank {eno} for {sym} "
                           f"({tx}) on {c}.")
                g.exons_by_rank[int(eno)] = (es, ee)
                self._exon_iv[c].append((es, ee))

    def _finalize(self):
        import sys as _sys
        n_noexon = 0
        n_flank = 0
        for key, g in self.genes.items():
            g.finalize()
            # A gene whose span is wider than its exon union means the gene BED and
            # the exon BED describe different things (different release, gene record
            # vs transcript extent, UTR handling). Breakpoints in that flank fall
            # back to a terminal exon, which used to produce a window excluding the
            # breakpoint itself. window(pos=...) now keeps it self-inclusive, but a
            # mismatched pair of BEDs is still a data problem worth flagging.
            if not g.exons_by_genomic:
                n_noexon += 1
            else:
                ex_lo = g.exons_by_genomic[0][0]
                ex_hi = g.exons_by_genomic[-1][1]
                if g.gstart < ex_lo or g.gend > ex_hi:
                    n_flank += 1
            self._by_chr_sorted[g.chr].append((g.gstart, g.gend, key))
        if n_noexon:
            _sys.stderr.write(f"[cnvbench] WARNING: {n_noexon} gene(s) have no exons in "
                              f"the exon BED; their breakpoints fall back to whole-gene "
                              f"windows.\n")
        if n_flank:
            _sys.stderr.write(f"[cnvbench] WARNING: {n_flank} gene(s) have a span wider "
                              f"than their exon union -- the gene and exon BEDs may come "
                              f"from different sources. Windows stay self-inclusive, but "
                              f"check the annotation pair.\n")
        for c in self._by_chr_sorted:
            self._by_chr_sorted[c].sort()
        for c in self._exon_iv:
            self._exon_iv[c].sort()

    # ---- queries ----
    def full_genes(self, chrom, s, e):
        out = set()
        for gstart, gend, key in self._by_chr_sorted.get(chrom, ()):
            if gstart > e:
                break
            if s <= gstart and gend <= e:
                out.add(key[0])
        return out

    def cut_genes(self, chrom, bp):
        out = {}
        for gstart, gend, key in self._by_chr_sorted.get(chrom, ()):
            if gstart > bp:
                break
            if gstart < bp < gend:
                out[key[0]] = self.genes[key]
        return out

    def overlaps_exon(self, chrom, s, e):
        ivs = self._exon_iv.get(chrom, ())
        # linear ok; could bisect. ivs sorted by start.
        for es, ee in ivs:
            if es > e:
                break
            if es <= e and s <= ee:
                return True
        return False

    @staticmethod
    def locus(gene, pos):
        # pos strictly inside gene span -> exon or intron (transcription rank)
        for es, ee, r in gene.exons_by_genomic:
            if es <= pos <= ee:
                return ("exon", r)
        # in a gap: find the two genomic-adjacent exons flanking pos
        g = gene.exons_by_genomic
        left_rank = right_rank = None
        for i in range(len(g) - 1):
            if g[i][1] < pos < g[i + 1][0]:
                left_rank = g[i][2]; right_rank = g[i + 1][2]
                break
        if left_rank is None or right_rank is None:
            # pos is inside the gene span but outside the exon extent: gene span
            # wider than the exon union, a single-exon gene, or an inconsistent
            # model. Degrade gracefully to the nearest terminal exon instead of
            # crashing on min(None, None).
            if not g:
                return ("exon", gene.min_rank or 1)
            return ("exon", g[0][2] if pos < g[0][0] else g[-1][2])
        # intron number = min of the two flanking exon ranks (works both strands)
        return ("intron", min(left_rank, right_rank))

    @staticmethod
    def window(gene, locus, tol=2, pos=None):
        """Genomic interval spanned by the +/-tol exons around `locus`.

        `pos` is the breakpoint the locus was derived from. Passing it makes the
        window self-inclusive, which matters when the gene span is wider than the
        exon union (different gene/transcript BED releases, UTR handling): there
        `locus` degrades to the nearest TERMINAL exon, whose +/-tol window can sit
        entirely to one side of `pos`. The match test requires the other event's
        breakpoint to fall inside the window, so without this union a truth event
        fails to match a byte-identical call. Measured on one gene: 1398 of 10498
        in-span positions had a window excluding themselves.
        """
        kind, k = locus
        if kind == "exon":
            lo_r, hi_r = k - tol, k + tol
        else:  # intron k is between rank k and k+1
            lo_r, hi_r = k - (tol - 1), k + tol
        lo_r = max(gene.min_rank or 1, lo_r)
        hi_r = min(gene.max_rank or gene.n, hi_r)
        starts = []; ends = []
        for r in range(lo_r, hi_r + 1):
            ex = gene.exons_by_rank.get(r)   # tolerate non-contiguous rank numbering
            if ex is None:
                continue
            starts.append(ex[0]); ends.append(ex[1])
        if not starts:                       # window collapsed -> whole-gene fallback
            lo, hi = gene.gstart, gene.gend
        else:
            lo, hi = min(starts), max(ends)  # genomic min/max -> strand handled
        if pos is not None:                  # keep the window self-inclusive
            lo = min(lo, pos); hi = max(hi, pos)
        return (lo, hi)
