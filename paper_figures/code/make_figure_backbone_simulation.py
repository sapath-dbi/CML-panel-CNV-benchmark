import os

from data import GAIN_COLOR, LOSS_COLOR, ROOT, out
from textsize import sizes

SIM = os.path.join(ROOT, "simulation")
FS = sizes(6.5)
PNG, PDF = out("figure_backbone_simulation.png"), out("figure_backbone_simulation.pdf")
src = open(os.path.join(SIM, "scripts", "step9", "s96_figure6_preview.py"), encoding="utf-8").read()
REP = [
    ('ROOT = Path(__file__).resolve().parents[2]', 'ROOT = Path(SIM)'),
    ('OUT = ROOT / "figures" / "preview_20261201"', 'OUT = Path(PNG).parent'),
    ('fig.savefig(OUT / "Figure6_backbone_simulation_preview.png", dpi=600)', 'fig.savefig(PNG, dpi=600)'),
    ('fig.savefig(OUT / "Figure6_backbone_simulation_preview.pdf")', 'fig.savefig(PDF)'),
    ('print("written", OUT)', 'pass'),
    ('LOSS, GAIN = "#a79fe0", "#e6a98c"', f'LOSS, GAIN = "{LOSS_COLOR}", "{GAIN_COLOR}"'),
    ('label="Called loss, copy number 1"', 'label="Detected loss, copy number 1"'),
    ('label="Called gain, copy number 3"', 'label="Detected gain, copy number 3"'),
    ('INK, MUTED, RULE = "#0b0b0b", "#52514e", "#dcdbd5"', 'INK, MUTED, RULE = "#0b0b0b", "#0b0b0b", "#dcdbd5"'),
    ('BACKBONE, BACKBONE_EDGE, BB_W = "#4a9ee0", "#0b3c78", 0.006', 'BACKBONE, BACKBONE_EDGE, BB_W = "#00b83a", "#00b83a", 0.009'),
    ('FS_LABEL, FS_SMALL, FS_TICK = 7, 6.2, 6.2', f'FS_LABEL, FS_SMALL, FS_TICK = {FS["label"]}, {FS["small"]}, {FS["small"]}'),
    ('fontsize=FS_LABEL + 0.5, color=INK', 'fontsize=FS_LABEL, color=INK'),
    ('GENE_Y = -1.0', 'GENE_Y = -1.1'),
    ('layout, y = [], -2.4', 'layout, y = [], -3.5'),
    ('FIGSIZE = (6.5, 6.85)', 'FIGSIZE = (6.5, 7.5)'),
    ('L, B, T, CW, GAPX = 0.215, 0.085, 0.945, 0.29, 0.105', 'L, B, T, CW, GAPX = 0.255, 0.105, 0.95, 0.275, 0.105'),
    ('fontsize=10, fontweight="bold"', f'fontsize={FS["letter"]}, fontweight="bold"'),
    ('fontsize=8.5, fontweight="bold"', f'fontsize={FS["title"]}, fontweight="bold"'),
    ('x0 - span * 0.60] * 2', 'x0 - span * 0.69] * 2'),
    ('x0 - span * 0.66, (top', 'x0 - span * 0.77, (top'),
    ('bbox_to_anchor=(0.5, 0.0), ncol=5', 'bbox_to_anchor=(0.5, 0.0), ncol=3'),
]
for a, b in REP:
    assert src.count(a) == 1, a
    src = src.replace(a, b)
exec(compile(src, "s96_figure6_preview.py", "exec"))
