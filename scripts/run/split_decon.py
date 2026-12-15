#!/usr/bin/env python3
import sys

src, dst, sample = sys.argv[1:4]
with open(src, encoding="utf-8", newline="") as fh, open(dst, "w", encoding="utf-8", newline="") as out:
    header = fh.readline()
    out.write(header)
    for line in fh:
        if line.split("\t")[1] == sample:
            out.write(line)
