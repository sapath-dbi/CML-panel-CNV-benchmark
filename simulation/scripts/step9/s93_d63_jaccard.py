import csv, glob, os, sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "scripts", "cnv-benchmark", "cnvbench"))
from evaluate_overlap import overlap_pct

EV = {"cdkn2a": ("chr9", 21861593, 22007658), "ikzf1": ("chr7", 50275254, 50395530)}
R = os.path.join(os.environ.get("SIM_DATA", os.path.expanduser("~")), "cn123", "nocen_runs")
WANT = {"cn1": lambda n: n < 2, "cn3": lambda n: n > 2, "cn2": lambda n: n != 2}


def one(pattern):
    f = glob.glob(pattern)
    assert len(f) == 1, (pattern, f)
    return f[0]


def score(run, locus, design, state, seed):
    c, a, b = EV[locus]
    segs = [(int(r["start"]) + 1, int(r["end"]), int(r["cn"])) for r in
            csv.DictReader(open(one(f"{run}/collect/*.call.cns")), delimiter="\t") if r["chromosome"] == c]
    on = [s for s in segs if s[1] >= a and s[0] <= b]
    hit = [s for s in on if WANT[state](s[2])]
    calls = ";".join(f"{s}-{e}:cn{n}" for s, e, n in on)
    if not hit:
        print(f"{locus}\t{state}\t{design}\t{seed}\t{calls}\t0\t\t0\t0\tno")
        return
    j, (s, e, _) = max((overlap_pct(s, e, a, b), (s, e, n)) for s, e, n in hit)
    print(f"{locus}\t{state}\t{design}\t{seed}\t{calls}\t{len(hit)}\t{s}-{e}\t{e - s + 1}\t{j:.3f}\t"
          f"{'yes' if j >= 0.5 else 'no'}")


print("locus\tstate\tdesign\tseed\tcalls_on_event\tn_right_type\tbest_call\tbest_call_bp\tjaccard\tdetected")
for run in sorted(glob.glob(f"{R}/*/*/cn*_s*")):
    grp, design, rs = run.split("/")[-3:]
    state, seed = rs.split("_s")
    for locus in (EV if grp == "shared" else [grp]):
        score(run, locus, design, state, seed)
