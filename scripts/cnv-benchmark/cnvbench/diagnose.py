#!/usr/bin/env python3
"""Diagnose low concordance: chr/build sanity + boundary-diff distribution."""
import argparse
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402


def ov_bp(a, b):
    lo = max(a["start"], b["start"]); hi = min(a["end"], b["end"])
    return hi - lo + 1 if hi >= lo else 0


def quint(x):
    x = sorted(x); n = len(x)
    return (x[0], x[n // 4], x[n // 2], x[(3 * n) // 4], x[-1])


def main():
    ap = argparse.ArgumentParser(description="Diagnostic near-miss report.")
    ap.add_argument("--truth", required=True)
    ap.add_argument("--input", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    truth = C.load_events(args.truth, "truth")
    inp = C.load_events(args.input, "input")
    tbc = defaultdict(list)
    for t in truth:
        tbc[t["chr"]].append(t)

    tchr = {t["chr"] for t in truth}
    ichr = {r["chr"] for r in inp}
    print("== chromosome naming ==")
    print(f"truth chrs: {sorted(tchr)[:5]} ... n={len(tchr)}")
    print(f"input chrs: {sorted(ichr)[:5]} ... n={len(ichr)}")
    print(f"shared: {len(tchr & ichr)} ; truth-only: {len(tchr - ichr)} ; input-only: {len(ichr - tchr)}")

    print("\n== coord range per shared chr (max end) — build hint ==")
    for c in sorted(tchr & ichr)[:10]:
        tm = max(t["end"] for t in truth if t["chr"] == c)
        im = max(r["end"] for r in inp if r["chr"] == c)
        print(f"  {c}: truth_max_end={tm:>12}  input_max_end={im:>12}")

    sdiffs, ediffs, rows = [], [], []
    type_ok = overlap_n = 0
    nonov = []
    for r in inp:
        best, bestov = None, 0
        for t in tbc.get(r["chr"], []):
            o = ov_bp(r, t)
            if o > bestov:
                bestov, best = o, t
        if best:
            overlap_n += 1
            sd = r["start"] - best["start"]; ed = r["end"] - best["end"]
            sdiffs.append(abs(sd)); ediffs.append(abs(ed))
            tok = r["cnv"] == best["cnv"]
            type_ok += tok
            rows.append((r, best, bestov, sd, ed, tok))
        else:
            nd = None
            for t in tbc.get(r["chr"], []):
                d = max(t["start"] - r["end"], r["start"] - t["end"], 0)
                nd = d if nd is None else min(nd, d)
            nonov.append((r, nd))

    print(f"\n== overlapping input events: {overlap_n} / {len(inp)} ==")
    if sdiffs:
        print(f"  |start_diff| min/Q1/med/Q3/max: {quint(sdiffs)}")
        print(f"  |end_diff|   min/Q1/med/Q3/max: {quint(ediffs)}")
        print(f"  type agreement              : {type_ok}/{overlap_n}")
        within = sum(1 for s, e in zip(sdiffs, ediffs) if s < 50 and e < 50)
        print(f"  both boundaries <50bp       : {within}/{overlap_n}")
    print(f"\n== non-overlapping input events: {len(nonov)} ==")
    lens = sorted(r["end"] - r["start"] + 1 for r, _ in nonov)
    if lens:
        n = len(lens)
        print(f"  size min/med/max: {lens[0]} / {lens[n // 2]} / {lens[-1]}")
        nds = sorted(d for _, d in nonov if d is not None)
        if nds:
            m = len(nds)
            print(f"  dist to nearest truth (same chr) min/med/max: {nds[0]} / {nds[m // 2]} / {nds[-1]}")

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w") as f:
        f.write("#in_chr\tin_start\tin_end\tin_cnv\tt_start\tt_end\tt_cnv\toverlap_bp\tstart_diff\tend_diff\ttype_match\n")
        for r, t, o, sd, ed, tok in rows:
            f.write(f'{r["chr"]}\t{r["start"]}\t{r["end"]}\t{r["cnv"]}\t'
                    f'{t["start"]}\t{t["end"]}\t{t["cnv"]}\t{o}\t{sd}\t{ed}\t{tok}\n')
    print(f"\nnear-miss table -> {args.out}")


if __name__ == "__main__":
    main()
