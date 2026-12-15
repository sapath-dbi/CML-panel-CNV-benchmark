import os
import statistics
import sys

PROJ = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.path.join(PROJ, "results", "step9_cn123")
DATA = os.environ.get("SIM_DATA", os.path.expanduser("~"))
H = os.path.join(DATA, "cn123")
sys.dont_write_bytecode = True
import adapters

LOCI = {"cdkn2a": ("chr9", 21861593, 22007658), "ikzf1": ("chr7", 50275254, 50395530)}
DESIGNS = ["V1", "V1_Twist25kb", "V1_Twist50kb", "V1_Twist100kb"]
LONG = "BV173_DNA.trimmed.dedup.bqsr_sorted"


def table(fn):
    with open(fn) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(head, l.rstrip("\n").split("\t"))) for l in fh]


def ov(c, s, e, C, S, E):
    return c == C and s < E and e >= S


md5 = {}
for x in table(os.path.join(RES, "datasets_check.tsv")):
    if x["locus"] == "cdkn2a":
        md5[("cdkn2a", x["state"], x["design"], x["seed"])] = x["md5"]
for x in table(os.path.join(RES, "datasets_check_ikzf1_bv.tsv")):
    md5[("ikzf1", x["state"], x["design"], x["seed"])] = x["md5"]
HEAD = ["scope", "locus", "state", "design", "seed", "run_dir", "exit_code", "seconds", "tumour_md5_run", "md5_matches_check_table",
        "callcns_segments_on_interval", "benchmark_converted_calls_on_interval", "panel_targets_by_segment_cn",
        "backbone_targets_by_segment_cn", "median_log2_panel_bins", "n_panel_bins", "median_log2_backbone_bins", "n_backbone_bins"]
out = []
for locus, (C, S, E) in LOCI.items():
    for d in DESIGNS:
        targets = []
        for l in open(os.path.join(PROJ, "design", "step9_nocen", d + ".nocen.bed")):
            f = l.rstrip("\n").split("\t")
            if ov(f[0], int(f[1]), int(f[2]), C, S, E):
                targets.append((int(f[1]), int(f[2]), "backbone" if len(f) > 3 and f[3].startswith("BB_") else "panel"))
        for st in ("cn1", "cn2", "cn3"):
            grp = "shared" if st == "cn2" else locus
            for seed in range(1, 11):
                W = os.path.join(H, "nocen_runs", grp, d, "%s_s%d" % (st, seed))
                r = ["WG_nocen", locus, st, d, seed, os.path.relpath(W, DATA)]
                tf = os.path.join(W, "times.tsv")
                tt = [l.rstrip("\n").split("\t") for l in open(tf)] if os.path.isfile(tf) else []
                r += [tt[-1][1], tt[-1][2]] if tt else ["not run", ""]
                cf0 = os.path.join(W, "cmd.txt")
                cmd = open(cf0).read().split("\n") if os.path.isfile(cf0) else []
                m = cmd[1].strip() if len(cmd) > 1 else ""
                key = ("cdkn2a" if st == "cn2" else locus, st, d, str(seed))
                r += [m, "yes" if m and m == md5.get(key) else "no"]
                cf = os.path.join(W, "collect", LONG + ".call.cns")
                rf = os.path.join(W, "collect", LONG + ".cnr")
                if not (os.path.isfile(cf) and os.path.isfile(rf)):
                    out.append(r + ["no output"] + [""] * 7)
                    continue
                segs = [x for x in table(cf) if ov(x["chromosome"], int(x["start"]), int(x["end"]), C, S, E)]
                r.append(";".join("%s-%s:cn%s:%.3f" % (x["start"], x["end"], x["cn"], float(x["log2"])) for x in segs) or "none")
                calls = [x for x in adapters.cnvkit(cf, "XY", "BV173") if x[0] == C and x[1] <= E and x[2] >= S]
                r.append(";".join("%d-%d:%s:%s" % (x[1], x[2], x[3], x[4]) for x in calls) or "none")
                for kind in ("panel", "backbone"):
                    cnt = {}
                    for a, b, k in targets:
                        if k != kind:
                            continue
                        cov = sorted({x["cn"] for x in segs if int(x["start"]) < b and int(x["end"]) > a})
                        k2 = "cn" + "+".join(cov) if cov else "none"
                        cnt[k2] = cnt.get(k2, 0) + 1
                    r.append(",".join("%s:%d" % kv for kv in sorted(cnt.items())) if cnt else "")
                bins = [x for x in table(rf) if ov(x["chromosome"], int(x["start"]), int(x["end"]), C, S, E)]
                for kind in ("panel", "backbone"):
                    v = [float(x["log2"]) for x in bins if (x["gene"].startswith("BB_")) == (kind == "backbone")]
                    r += ["%.3f" % statistics.median(v) if v else "", len(v)]
                out.append(r)
fn = os.path.join(RES, "cnvkit_nocen_raw.tsv")
with open(fn, "w", newline="\n") as fh:
    fh.write("\t".join(HEAD) + "\n")
    for r in out:
        fh.write("\t".join(map(str, r)) + "\n")
print("raw rows %d, not run/no output %d, exit!=0 %d, md5 no %d -> %s" % (
    len(out), sum(1 for r in out if r[6] == "not run" or r[10] == "no output"), sum(1 for r in out if str(r[6]) != "0"),
    sum(1 for r in out if r[9] != "yes"), fn))
rows = [dict(zip(HEAD, map(str, r))) for r in out]
summ = []
for lo in ("cdkn2a", "ikzf1"):
    for st in ("cn1", "cn2", "cn3"):
        for d in DESIGNS:
            ok = [x for x in rows if x["locus"] == lo and x["state"] == st and x["design"] == d
                  and x["callcns_segments_on_interval"] not in ("no output", "")]
            want = {"cn1": "loss", "cn3": "gain"}.get(st)
            n = 0
            for x in ok:
                calls = [c for c in x["benchmark_converted_calls_on_interval"].split(";") if c != "none"]
                if (want is None and calls) or (want and any(c.split(":")[1] == want for c in calls)):
                    n += 1
            v = [float(x["median_log2_panel_bins"]) for x in ok if x["median_log2_panel_bins"]]
            summ.append([lo, st, d, n, len(ok)] + (["%.3f" % statistics.median(v), "%.3f" % min(v), "%.3f" % max(v)] if v else ["", "", ""]))
fn2 = os.path.join(RES, "cnvkit_nocen_summary.tsv")
with open(fn2, "w", newline="\n") as fh:
    fh.write("\t".join(["locus", "state", "design", "runs_with_call", "n_runs", "panel_bins_median_log2_median", "min", "max"]) + "\n")
    for r in summ:
        fh.write("\t".join(map(str, r)) + "\n")
print("summary rows %d -> %s" % (len(summ), fn2))
