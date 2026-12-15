import os
from concurrent.futures import ThreadPoolExecutor

from collect_results import runs, write_csv, write_metrics
from data import LIBS, SCRIPTS, bench, scoring_truth, sensitivity_analyses, setting_analyses, settings
from score import LIBS as SCORED, TOOL, TYPES, clean, fingerprint, run, sanitise, score

MEASURES = {"jaccard": os.path.join(TOOL, "evaluate_overlap.py"), "reciprocal": os.path.join(SCRIPTS, "evaluate_reciprocal.py")}


def rescore(lib, tool, base, measure, minimum):
    main = bench(lib, tool)
    inp = os.path.join(main, "input.tsv")
    truth = os.path.join(main, "jaccard", "gt_bedified", "bedified.tsv")
    raw_truth = scoring_truth(SCORED[lib][0])
    out = os.path.join(bench(lib, tool, base), "overlap")
    cmds = [[MEASURES[measure], "--truth", truth, "--input", inp, "--out-dir", dst, "--min-overlap", minimum, "--cnv-types", scope, "--raw-truth", raw_truth]
            for scope, dst in [("gain,loss", os.path.join(out, "eval_overlap"))] + [(t, os.path.join(out, "by_type", t, "eval_overlap")) for t in TYPES]]
    fail = run(cmds)
    if fail:
        raise SystemExit("scoring failed %s %s %s: %s" % (base, lib, tool, fail[1]))
    sanitise(out)
    with open(os.path.join(out, "run_manifest.txt"), "w", encoding="utf-8", newline="\n") as fh:
        for k, v in (("INPUT", inp), ("TRUTH", truth), ("RAW TRUTH", raw_truth)):
            fh.write("%-17s: %s\n" % (k, fingerprint(v)))
        for c in cmds:
            fh.write(clean("python " + " ".join(c)) + "\n")
    return lib, tool, bench(lib, tool, base)


for base in sensitivity_analyses():
    name = os.path.basename(base)
    found = []
    for folder in sorted(d for d in os.listdir(os.path.join(base, "tools")) if os.path.isdir(os.path.join(base, "tools", d))):
        libs = [lib for lib, _, _ in LIBS if os.path.isdir(os.path.join(base, "tools", folder, "raw", lib))]
        for lib in libs:
            excluded, note = score(lib, folder, base)
            found.append((lib, folder, bench(lib, folder, base)))
            print(name, lib, folder, "excluded calls:", excluded, note)
    if found:
        write_metrics(base, found)

for base in setting_analyses():
    ranking = []
    for s in settings(base):
        folder = os.path.join(base, s["name"])
        jobs = [(lib, tool) for lib, tool, _ in runs()]
        with ThreadPoolExecutor(max_workers=8) as pool:
            found = list(pool.map(lambda j: rescore(j[0], j[1], folder, s["measure"], s["min_overlap"]), jobs))
        pooled = [m for m in write_metrics(folder, found, "overlap")[1] if m["type"] == "all"]
        for m in pooled:
            rank = 1 + sum(round(o["f1"], 4) > round(m["f1"], 4) for o in pooled)
            ranking.append(dict(setting=s["name"], measure=s["measure"], min_overlap=s["min_overlap"], tool=m["tool"], TP=m["TP"], FN=m["FN"], FP=m["FP"],
                                precision=m["precision"], recall=m["recall"], f1=m["f1"], rank_by_f1=rank))
        print(os.path.basename(base), s["name"], "scored", len(found))
    write_csv(os.path.join(base, "ranking.csv"), ranking)
