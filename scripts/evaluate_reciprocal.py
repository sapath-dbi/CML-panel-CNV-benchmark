import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "cnv-benchmark", "cnvbench"))
import evaluate_overlap


def reciprocal(s1, e1, s2, e2):
    inter = min(e1, e2) - max(s1, s2) + 1
    if inter <= 0:
        return 0.0
    return min(inter / (e1 - s1 + 1), inter / (e2 - s2 + 1))


evaluate_overlap.overlap_pct = reciprocal
evaluate_overlap.main()
