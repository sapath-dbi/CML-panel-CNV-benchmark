#!/usr/bin/env python3
import os
import sys

import numpy as np
import pandas as pd

PROD = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = os.environ["CML_CNVZ_DEPTH"]
PANELS = {"V1": (os.path.join(R, "V1", "cnv_z"), os.path.join(PROD, "panels", "V1.bed"), {"BV173_V1": "BV173_DNA", "K562_V1": "K562_DNA", "KCL22_V1": "KCL22_DNA", "OM9_22_V1": "OM9_22_DNA"})}
CN_LOW, CN_HIGH, Z = 1.2, 2.8, 2.3

for panel in sys.argv[1:] or list(PANELS):
    d, bed_path, wanted = PANELS[panel]
    log = []
    files = sorted(f for f in os.listdir(d) if f.startswith("Fx-mdepth-") and f.endswith(".csv"))
    print(panel, "cohort size", len(files), flush=True)
    frames = [pd.read_csv(os.path.join(d, f), usecols=["Chr", "Position", "prop"], dtype={"Chr": str, "Position": np.int64, "prop": np.float64}) for f in files]
    chrom, pos = frames[0]["Chr"].to_numpy(), frames[0]["Position"].to_numpy()
    for f in frames[1:]:
        assert (f["Position"].to_numpy() == pos).all()
    M = np.column_stack([f["prop"].to_numpy() for f in frames])
    del frames
    bed = pd.read_csv(bed_path, sep="\t", header=None, usecols=[0, 1, 2], names=["chr", "start", "end"], dtype={"chr": str})
    where = {ch: np.nonzero(chrom == ch)[0] for ch in bed["chr"].unique()}
    for lib, key in wanted.items():
        i = next(k for k, f in enumerate(files) if key in f)
        others = np.delete(M, i, axis=1)
        with np.errstate(divide="ignore", invalid="ignore"):
            mean, std = others.mean(axis=1), others.std(axis=1, ddof=1)
            cn = 2 * M[:, i] / mean
            z = (M[:, i] - mean) / std
            ok = ((cn < CN_LOW) | (cn > CN_HIGH)) & (np.abs(z) >= Z) & np.isfinite(z) & np.isfinite(cn)
        calls = []
        for t in bed.itertuples(index=False):
            idx = where[t.chr]
            a, b = np.searchsorted(pos[idx], t.start, side="right"), np.searchsorted(pos[idx], t.end, side="right")
            sub = idx[a:b]
            hit = sub[ok[sub]]
            calls.append((t.chr, t.start + 1, t.end, ("gain" if z[hit].mean() > 0 else "loss") if len(hit) else None))
        target = [c for c in calls if c[3]]
        merged = []
        previous = None
        for c in calls:
            if c[3] and previous and previous[3] == c[3] and merged[-1][0] == c[0]:
                merged[-1][2] = max(merged[-1][2], c[2])
            elif c[3]:
                merged.append([c[0], c[1], c[2], c[3]])
            previous = c if c[3] else None
        out = os.path.join(PROD, lib, "cnv_z_leave_one_out", "results")
        os.makedirs(out, exist_ok=True)
        for name, fname, rows in (("target", f"targets_{lib}.tsv", target), ("merged", f"events_{lib}.tsv", merged)):
            with open(os.path.join(out, fname), "w", newline="\n") as fh:
                for r in rows:
                    fh.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\tNA\t{lib}_cnvz_loo_{name}\n")
        line = f"{lib}: cohort {M.shape[1]}, others {others.shape[1]}, bases passing {int(ok.sum())} of {len(ok)}, targets flagged {len(target)} of {len(bed)}, merged calls {len(merged)}, |z| max {np.nanmax(np.abs(z[np.isfinite(z)])):.2f}"
        print(line, flush=True)
        log.append(line)
    open(os.path.join(PROD, "resources", f"cnvz_loo_{panel}.log"), "w").write("\n".join(log) + "\n")
