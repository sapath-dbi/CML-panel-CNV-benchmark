import os
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations

from collect_results import write_metrics
from data import LIBS, PAIRS, TOOLS, bench, capture_regions, on_target, scoring_truth, tsv
from score import LIBS as SCORED, TOOL, TYPES, clean, fingerprint, run, sanitise


def intersections(lib, a, b):
    calls = {t: tsv(bench(lib, t), "input.tsv") for t in (a, b)}
    found = set()
    for ca in calls[a]:
        for cb in calls[b]:
            if ca[0] == cb[0] and ca[3] == cb[3] and int(ca[1]) <= int(cb[2]) and int(cb[1]) <= int(ca[2]):
                found.add((ca[0], max(int(ca[1]), int(cb[1])), min(int(ca[2]), int(cb[2])), ca[3], ca[4] if ca[4] == cb[4] else "NA"))
    return sorted(found)


def score_pair(lib, a, b):
    d = os.path.join(PAIRS, f"{a}+{b}", lib)
    os.makedirs(d)
    inp = os.path.join(d, "input.tsv")
    regions = capture_regions(SCORED[lib][1])
    found = intersections(lib, a, b)
    for path, keep in ((inp, True), (os.path.join(d, "off_target.tsv"), False)):
        with open(path, "w", newline="\n", encoding="ascii") as fh:
            for c, s, e, kind, cn in found:
                if on_target(c, s, e, regions) == keep:
                    fh.write(f"{c}\t{s}\t{e}\t{kind}\t{cn}\t{lib}_{a}+{b}\n")
    truth = os.path.join(bench(lib, "cnvkit"), "jaccard", "gt_bedified", "bedified.tsv")
    raw_truth = scoring_truth(SCORED[lib][0])
    out = os.path.join(d, "jaccard")
    cmds = [[os.path.join(TOOL, "evaluate_overlap.py"), "--truth", truth, "--input", inp, "--out-dir", dst, "--min-overlap", "0.5", "--cnv-types", scope, "--raw-truth", raw_truth]
            for scope, dst in [("gain,loss", os.path.join(out, "eval_overlap"))] + [(t, os.path.join(out, "by_type", t, "eval_overlap")) for t in TYPES]]
    fail = run(cmds)
    if fail:
        raise SystemExit("pair scoring failed %s %s+%s: %s" % (lib, a, b, fail[1]))
    sanitise(out)
    with open(os.path.join(out, "run_manifest.txt"), "w", encoding="utf-8", newline="\n") as fh:
        for k, v in [("INPUT", inp), ("TRUTH", truth), ("RAW TRUTH", raw_truth)] + [(f"CALLS {t}", os.path.join(bench(lib, t), "input.tsv")) for t in (a, b)]:
            fh.write("%-17s: %s\n" % (k, fingerprint(v)))
        for c in cmds:
            fh.write(clean("python " + " ".join(c)) + "\n")
    return lib, f"{a}+{b}", d


jobs = [(lib, a, b) for a, b in combinations([t for t, _ in TOOLS], 2) for lib, _, _ in LIBS]
os.makedirs(PAIRS)
with ThreadPoolExecutor(max_workers=8) as pool:
    found = list(pool.map(lambda j: score_pair(*j), jobs))
write_metrics(PAIRS, found, names=("metrics_by_pair_library.csv", "metrics_pooled_by_pair.csv"))
print(len(jobs) // len(LIBS), "pairs scored in", len(LIBS), "libraries")
