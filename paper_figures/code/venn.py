from math import acos, pi, sqrt

from matplotlib.patches import Circle

from data import INK, truth_platforms
from textsize import sizes

LINES = [("OM9_22_V1", "OM9;22"), ("BV173_V1", "BV173")]
PLATFORMS = {"WGS": ("#008300", "#006c00", "WGS truth events"), "Array": ("#c79200", "#8f6900", "Supported by SNP array")}
NARROW = 0.45
WIDTH, HEIGHT = 13.6, 2.1
CENTERS, LEGEND_X = (3.5, 8.3), 9.75
FS = sizes(WIDTH)


def lens(r1, r2, d):
    if d >= r1 + r2:
        return 0.0
    if d <= abs(r1 - r2):
        return pi * min(r1, r2) ** 2
    a = r1 ** 2 * acos((d ** 2 + r1 ** 2 - r2 ** 2) / (2 * d * r1)) + r2 ** 2 * acos((d ** 2 + r2 ** 2 - r1 ** 2) / (2 * d * r2))
    return a - 0.5 * sqrt((-d + r1 + r2) * (d + r1 - r2) * (d - r1 + r2) * (d + r1 + r2))


def distance(r1, r2, shared):
    lo, hi = abs(r1 - r2), r1 + r2
    if shared >= pi * min(r1, r2) ** 2 - 1e-12:
        return lo
    if shared <= 0:
        return hi * 1.08
    for _ in range(200):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if lens(r1, r2, mid) > shared else (lo, mid)
    return (lo + hi) / 2


def counts():
    found = []
    for lib, name in LINES:
        labels = [p for _, p in truth_platforms(lib)]
        found.append(dict(library=lib, name=name, both=labels.count("both"), wgs_only=labels.count("WGS only"), array_only=labels.count("array only")))
    return found


def draw(ax, c, number_size=FS["letter"]):
    (wgs_fill, wgs_edge, _), (array_fill, array_edge, _) = PLATFORMS["WGS"], PLATFORMS["Array"]
    n_wgs, n_array, shared = c["both"] + c["wgs_only"], c["both"] + c["array_only"], c["both"]
    scale = 1 / sqrt(max(n_wgs, n_array) / pi)
    r1, r2 = sqrt(n_wgs / pi) * scale, sqrt(n_array / pi) * scale
    d = distance(r1, r2, shared * scale ** 2)
    x1, x2 = -d / 2, d / 2
    inner = d <= abs(r1 - r2) + 1e-9
    if inner:
        x1, x2 = (r1 - r2, 0.0) if r1 <= r2 else (0.0, r2 - r1)
    for x, r, fill, edge in ((x1, r1, wgs_fill, wgs_edge), (x2, r2, array_fill, array_edge)):
        ax.add_patch(Circle((x, 0), r, facecolor=fill, alpha=0.16, edgecolor="none"))
        ax.add_patch(Circle((x, 0), r, facecolor="none", edgecolor=edge, lw=1.8))
    number = dict(ha="center", va="center", fontsize=number_size, fontweight="bold")
    if inner:
        (xs, rs), (xb, rb), only, col = ((x1, r1), (x2, r2), c["array_only"], array_edge) if r1 <= r2 else ((x2, r2), (x1, r1), c["wgs_only"], wgs_edge)
        ax.text(xs, 0, str(shared), color=INK, **number)
        if not only:
            pass
        elif (xb + rb) - (xs + rs) >= NARROW:
            ax.text((xs + rs + xb + rb) / 2, 0, str(only), color=INK, **number)
        else:
            ax.text(xb + rb + 0.08, 0, str(only), color=col, **dict(number, ha="left"))
    else:
        left, right = x2 - r2, x1 + r1
        ax.text((left + right) / 2, 0, str(shared), color=INK, **number)
        for value, a, b, edge, side, col in ((c["wgs_only"], x1 - r1, left, x1 - r1, -1, wgs_edge), (c["array_only"], right, x2 + r2, x2 + r2, 1, array_edge)):
            if b - a >= NARROW:
                ax.text((a + b) / 2, 0, str(value), color=INK, **number)
            else:
                ax.text(edge + side * 0.08, 0, str(value), color=col, **dict(number, ha="left" if side > 0 else "right"))
    ax.set_xlim(-1.3, 1.3)
    ax.set_ylim(-1.04, 1.04)
    ax.set_aspect("equal")
    ax.axis("off")


def handles():
    return [Circle((0, 0), 1, facecolor=fill, alpha=0.4, edgecolor=edge, label=label) for fill, edge, label in PLATFORMS.values()]


def strip(sub, found):
    size = HEIGHT - 0.16
    unit = size / 2.08
    for c, cx in zip(found, CENTERS):
        ax = sub.add_axes([(cx - 1.3 * unit) / WIDTH, 0.08 / HEIGHT, 2.6 * unit / WIDTH, size / HEIGHT])
        draw(ax, c)
        tx = (cx - 1.3 * unit - 0.4) / WIDTH
        sub.text(tx, 0.56, c["name"], fontsize=FS["title"], fontweight="bold", color=INK, ha="right", va="bottom")
        sub.text(tx, 0.52, f'{c["both"] + c["wgs_only"] + c["array_only"]} truth events', fontsize=FS["label"], color=INK, ha="right", va="top")
    sub.legend(handles=handles(), loc="center left", bbox_to_anchor=(LEGEND_X / WIDTH, 0.5), ncol=1, frameon=False, fontsize=FS["label"], handlelength=1.4, handleheight=1.1, labelspacing=0.5)
