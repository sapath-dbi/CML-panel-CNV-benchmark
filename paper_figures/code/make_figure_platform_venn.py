import csv

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

import venn
from data import out

plt.rcParams["font.family"] = ["Arial", "DejaVu Sans"]
plt.rcParams["pdf.fonttype"] = 42

found = venn.counts()
fig = plt.figure(figsize=(venn.WIDTH, venn.HEIGHT), facecolor="white")
venn.strip(fig, found)
fig.savefig(out("figure_platform_venn.png"), dpi=600)
fig.savefig(out("figure_platform_venn.pdf"))
with open(out("figure_platform_venn_values.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["cell_line", "wgs_and_array", "wgs_only", "array_only", "detected_by_wgs", "detected_by_array", "truth_events"])
    for c in found:
        w.writerow([c["name"], c["both"], c["wgs_only"], c["array_only"], c["both"] + c["wgs_only"], c["both"] + c["array_only"], c["both"] + c["wgs_only"] + c["array_only"]])
for c in found:
    print(c)
