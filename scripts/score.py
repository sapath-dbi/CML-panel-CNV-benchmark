import csv
import hashlib
import os
import shutil
import subprocess
import sys

from data import CALLERS, PANELS, ROOT, SCRIPTS, WORK, bench, caller_events, capture_regions, on_target, scoring_truth

TOOL = os.path.join(SCRIPTS, "cnv-benchmark", "cnvbench")
LIBS = {"BV173_V1": ("BV173", "V1", "XY", "BV173_DNA"),
        "K562_V1": ("K562", "V1", "XX", "K562_DNA"), "KCL22_V1": ("KCL22", "V1", "XX", "KCL22_DNA"),
        "OM9_22_V1": ("OM9_22", "V1", "XX", "OM9_22_DNA")}
TYPES = ("gain", "loss")
PRIMARY = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}


def clean(text):
    for b in (WORK + "\\", WORK.replace("\\", "/") + "/", ROOT + "\\", ROOT.replace("\\", "/") + "/"):
        text = text.replace(b, "")
    return text.replace("\\", "/")


def fingerprint(p):
    data = open(p, "rb").read()
    return "%s | %d bytes | %d lines | sha256 %s" % (clean(p), len(data), data.count(b"\n"), hashlib.sha256(data).hexdigest())


def py(args):
    p = subprocess.run([sys.executable, "-B"] + args, capture_output=True, text=True, encoding="utf-8", errors="replace")
    return p.returncode, p.stderr


def make_input(lib, tool, dst, base=ROOT):
    src = caller_events(lib, tool, base)
    sid = "%s_%s" % (lib, tool)
    regions = capture_regions(LIBS[lib][1])
    rows = [(r["chrom"], int(r["start"]), int(r["end"]), r["type"], "NA", sid) for r in csv.DictReader(open(src, encoding="ascii"), delimiter="\t")]
    kept = [r for r in rows if r[0] in PRIMARY]
    inside = [on_target(r[0], int(r[1]), int(r[2]), regions) for r in kept]
    for path, keep in ((dst, True), (os.path.join(os.path.dirname(dst), "off_target.tsv"), False)):
        with open(path, "w", newline="\n", encoding="ascii") as fh:
            for r, k in zip(kept, inside):
                if k == keep:
                    fh.write("\t".join(map(str, r)) + "\n")
    return src, len(rows) - len(kept), inside.count(False)


def manifest(path, inputs, excluded, off, cmds, failure=None):
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("cnvbench version : %s\n" % open(os.path.join(SCRIPTS, "cnv-benchmark_commit.txt")).read().strip())
        for k, v in inputs:
            fh.write("%-17s: %s\n" % (k, fingerprint(v)))
        fh.write("%-17s: %d\n" % ("EXCLUDED CALLS", excluded))
        fh.write("%-17s: %d\n" % ("OFF-TARGET CALLS", off))
        for c in cmds:
            fh.write(clean("python " + " ".join(c)) + "\n")
        if failure:
            fh.write("exit             : %d\n%s\n" % failure)


def run(cmds):
    for c in cmds:
        rc, err = py(c)
        if rc:
            return rc, clean(err.strip())
    return None


def sanitise(d):
    for dp, _, fs in os.walk(d):
        for f in fs:
            p = os.path.join(dp, f)
            t = open(p, encoding="utf-8").read()
            open(p, "w", encoding="utf-8", newline="\n").write(clean(t) if f.endswith(".txt") else t)


def score(lib, tool, base=ROOT):
    truth, panel = LIBS[lib][0], LIBS[lib][1]
    gt = scoring_truth(truth)
    bed = os.path.join(PANELS, panel + ".bed")
    out = bench(lib, tool, base)
    if os.path.isdir(out):
        shutil.rmtree(out)
    os.makedirs(out)
    inp = os.path.join(out, "input.tsv")
    src, excluded, off = make_input(lib, tool, inp, base)
    inputs = [("SOURCE", src), ("INPUT", inp), ("OFF-TARGET", os.path.join(out, "off_target.tsv")), ("GT", gt), ("BED", bed)]

    jac = os.path.join(out, "jaccard")
    jb = os.path.join(jac, "gt_bedified")
    cmds = [[os.path.join(TOOL, "bedify.py"), "--gt", gt, "--bed", bed, "--out-dir", jb, "--cnv-types", "gain,loss"]]
    for scope, dst in [("gain,loss", os.path.join(jac, "eval_overlap"))] + [(t, os.path.join(jac, "by_type", t, "eval_overlap")) for t in TYPES]:
        cmds.append([os.path.join(TOOL, "evaluate_overlap.py"), "--truth", os.path.join(jb, "bedified.tsv"), "--input", inp, "--out-dir", dst,
                     "--min-overlap", "0.5", "--cnv-types", scope, "--raw-truth", gt])
    fail = run(cmds)
    if fail:
        sys.exit("jaccard failed %s %s: %s" % (lib, tool, fail[1]))
    sanitise(jac)
    manifest(os.path.join(jac, "run_manifest.txt"), inputs, excluded, off, cmds)

    bp = os.path.join(out, "breakpoint")
    bb, be = os.path.join(bp, "gt_bedified"), os.path.join(bp, "eval_breakpoint")
    cmds = [[os.path.join(TOOL, "bedify.py"), "--gt", gt, "--bed", bed, "--out-dir", bb, "--cnv-types", "gain,loss"],
            [os.path.join(TOOL, "evaluate.py"), "--truth", os.path.join(bb, "bedified.tsv"), "--input", inp, "--out-dir", be, "--tol", "50", "--cnv-types", "gain,loss"]]
    if os.path.getsize(inp):
        cmds.append([os.path.join(TOOL, "diagnose.py"), "--truth", os.path.join(bb, "bedified.tsv"), "--input", inp, "--out", os.path.join(be, "near_miss.tsv")])
    fail = run(cmds)
    if fail and os.path.isdir(be) and not os.listdir(be):
        os.rmdir(be)
    sanitise(bp)
    manifest(os.path.join(bp, "run_manifest.txt"), inputs, excluded, off, cmds, fail)
    return excluded, "breakpoint not scored: " + fail[1].splitlines()[-1] if fail else ""


if __name__ == "__main__":
    for lib in LIBS:
        for tool, *_ in CALLERS:
            excluded, note = score(lib, tool)
            print(lib, tool, "excluded calls:", excluded, note)
