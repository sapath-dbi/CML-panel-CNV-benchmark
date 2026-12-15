import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "step2"))
from simlib import Targets, uniform, MAX_FRAGMENT

DESIGNS = ["V1", "V1_Twist25kb", "V1_Twist50kb", "V1_Twist100kb", "V2"]
CHROM = "chr9"
SEG1 = (21861592, 21973248)
SEG2 = (21973248, 22007658)


def segment_of(chrom, pos):
    if chrom != CHROM:
        return 0
    if SEG1[0] <= pos < SEG1[1]:
        return 1
    if SEG2[0] <= pos < SEG2[1]:
        return 2
    return 0
