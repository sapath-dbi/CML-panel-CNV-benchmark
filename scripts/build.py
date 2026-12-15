import hashlib
import os
import shutil
import subprocess
import sys

SCRIPTS = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPTS)
from data import DATA, DOC, FIGURES, INPUTS, ROOT, TABLES, TEXT, TRUTH, out, output_dirs, output_files, sensitivity_analyses

STEPS = [(SCRIPTS, "combine_truth.py"), (SCRIPTS, "convert.py"), (SCRIPTS, "score.py"), (SCRIPTS, "collect_results.py"), (SCRIPTS, "sensitivity.py"), (SCRIPTS, "score_pairs.py")] + [(TEXT, s) for s in (
    "make_table_truth.py", "make_table_calls.py", "make_table_goi_detection.py", "make_table_goi_targets.py", "make_table_usage.py", "make_table_capture_gap.py", "make_table_wgs_array.py", "make_table_shared_calls.py",
    "make_table_caller_pairs.py", "make_figure_caller_pairs.py", "make_table_batch_shared_events.py", "make_table_match_threshold.py", "make_table_sensitivity_callers.py", "make_table_truth_events.py", "make_table_truth_event_targets.py", "make_figure_array_wgs_loci.py", "make_figure_overall_performance.py",
    "make_figure_events.py", "make_figure_platform_venn.py", "make_figure_performance_by_type.py", "make_figure_resources.py", "make_figure_assessable_truth.py", "make_figure_truth_counts.py", "make_figure_array_truth_match.py", "make_figure_backbone_simulation.py",
    "make_manuscript_numbers.py", "build_figures_tables.py", "build_supplementary.py", "build_supplementary_tables.py")]
DESIGN = os.path.join(ROOT, "simulation", "design")
FIGURE6 = [out("figure_backbone_simulation.png"), out("figure_backbone_simulation.pdf")]


def sha256(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def walk(top):
    return [os.path.join(dp, f) for dp, _, fs in os.walk(top) for f in fs]


def rel(p):
    return os.path.relpath(p, ROOT).replace("\\", "/")


def inputs():
    found = [p for p in walk(TRUTH) if not rel(p).startswith("truth/build/")]
    for base in [ROOT] + sensitivity_analyses():
        tools = os.path.join(base, "tools")
        for t in sorted(d for d in os.listdir(tools) if os.path.isdir(os.path.join(tools, d))):
            for sub in ("raw", "resources"):
                found += walk(os.path.join(tools, t, sub))
    for sub in ("design", "results"):
        found += walk(os.path.join(ROOT, "simulation", sub))
    return sorted(rel(p) for p in found)


def check_inputs():
    listed = dict(reversed(l.rstrip("\n").split("  ", 1)) for l in open(INPUTS, encoding="utf-8"))
    present = inputs()
    optional = set() if os.path.isdir(DESIGN) else {f for f in listed if f.startswith("simulation/design/")}
    problems = sorted((set(listed) - optional) ^ set(present)) + [f for f in present if f in listed and sha256(os.path.join(ROOT, f)) != listed[f]]
    if problems:
        sys.exit("inputs differ from INPUTS_SHA256SUMS: " + ", ".join(problems))
    return not optional


def check_closed():
    busy = []
    for f in output_files():
        if os.path.isfile(f):
            try:
                open(f, "r+b").close()
            except PermissionError:
                busy.append(rel(f))
    if busy:
        sys.exit("close these files first: " + ", ".join(busy))


if __name__ == "__main__":
    designs = check_inputs()
    check_closed()
    kept = {} if designs else {f: open(f, "rb").read() for f in FIGURE6}
    for d in output_dirs():
        if os.path.isdir(d):
            shutil.rmtree(d)
    for f in output_files():
        if os.path.isfile(f):
            os.remove(f)
    for d in (DATA, FIGURES, TABLES):
        os.makedirs(d)
    os.makedirs(DOC, exist_ok=True)
    env = dict(os.environ, SOURCE_DATE_EPOCH="0", PYTHONHASHSEED="0", PYTHONIOENCODING="utf-8", PYTHONPATH=SCRIPTS)
    for folder, step in STEPS:
        print("==", step, flush=True)
        if step == "make_figure_backbone_simulation.py" and not designs:
            for f, b in kept.items():
                open(f, "wb").write(b)
            continue
        subprocess.run([sys.executable, "-B", os.path.join(folder, step)], cwd=folder, env=env, check=True)
    built = sorted(rel(p) for d in output_dirs() for p in walk(d)) + sorted(rel(f) for f in output_files() if os.path.isfile(f) and not f.endswith("MANIFEST.tsv") and not f.startswith(DOC + os.sep))
    with open(os.path.join(ROOT, "MANIFEST.tsv"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("inputs\tINPUTS_SHA256SUMS\t%s\n" % sha256(INPUTS))
        fh.write("sha256\tfile\n")
        for f in built:
            fh.write("%s\t%s\n" % (sha256(os.path.join(ROOT, f)), f))
    print("built files:", len(built))
