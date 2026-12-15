from math import hypot

from matplotlib.text import Text
from matplotlib.transforms import Bbox

from data import INK

NEAR = ((9, 0, "left", "center"), (-9, 0, "right", "center"), (0, 10, "center", "bottom"), (0, -10, "center", "top"),
        (8, 8, "left", "bottom"), (-8, 8, "right", "bottom"), (8, -8, "left", "top"), (-8, -8, "right", "top"))
FAR = ((20, 0, "left", "center"), (-20, 0, "right", "center"), (0, 22, "center", "bottom"), (0, -22, "center", "top"),
       (20, 16, "left", "bottom"), (-20, 16, "right", "bottom"), (20, -16, "left", "top"), (-20, -16, "right", "top"),
       (34, 0, "left", "center"), (-34, 0, "right", "center"), (0, 36, "center", "bottom"), (0, -36, "center", "top"),
       (32, 28, "left", "bottom"), (-32, 28, "right", "bottom"), (32, -28, "left", "top"), (-32, -28, "right", "top"))


PLATE = dict(fc="white", ec="none", pad=0.6)


def gap(box, x, y):
    return hypot(max(box.x0 - x, 0, x - box.x1), max(box.y0 - y, 0, y - box.y1))


def crosses(box, a, b):
    if box.contains(*a) or box.contains(*b):
        return True
    t0, t1 = 0.0, 1.0
    dx, dy = b[0] - a[0], b[1] - a[1]
    for p, q in ((-dx, a[0] - box.x0), (dx, box.x1 - a[0]), (-dy, a[1] - box.y0), (dy, box.y1 - a[1])):
        if p == 0:
            if q < 0:
                return False
        elif p < 0:
            t0 = max(t0, q / p)
        else:
            t1 = min(t1, q / p)
    return t0 <= t1


def text_box(t, renderer):
    t.update_positions(renderer)
    return Text.get_window_extent(t, renderer)


def leader(t, renderer):
    box = text_box(t, renderer)
    return ((box.x0 + box.x1) / 2, (box.y0 + box.y1) / 2), tuple(t.axes.transData.transform(t.xy))


def place(ax, points, others=(), avoid=(), radius=7, **style):
    renderer = ax.figure.canvas.get_renderer()
    frame = ax.get_window_extent(renderer).expanded(1.02, 1.0)
    scale = ax.figure.dpi / 72
    marks = [tuple(ax.transData.transform(p[:2])) for p in list(points) + list(others)]
    sizes = [radius * scale] * len(points) + [(o[3] if len(o) > 3 else radius) * scale for o in others]
    boxes = [Bbox.from_bounds(x - r, y - r, 2 * r, 2 * r) for (x, y), r in zip(marks, sizes)]
    labels = [text_box(t, renderer).expanded(1.04, 1.08) for t in avoid]
    lines = [leader(t, renderer) for t in avoid if t.arrow_patch is not None]
    placed = []
    for i, (x, y, text) in enumerate(points):
        px, py = marks[i]
        chosen, backup = None, None
        for near, options in ((True, NEAR), (False, FAR)):
            for dx, dy, ha, va in options:
                t = ax.annotate(text, (x, y), xytext=(dx, dy), textcoords="offset points", ha=ha, va=va, annotation_clip=False, zorder=6, bbox=PLATE,
                                arrowprops=None if near else dict(arrowstyle="-", color=INK, lw=0.7, shrinkA=1, shrinkB=radius), **style)
                box = text_box(t, renderer).expanded(1.04, 1.08)
                ok = (frame.contains(box.x0, box.y0) and frame.contains(box.x1, box.y1) and not any(box.overlaps(b) for b in boxes)
                      and not any(box.overlaps(b) for b in labels) and not any(crosses(box, *s) for s in lines))
                if ok and near:
                    backup = backup or (dx, dy, ha, va)
                    ok = gap(box, px, py) < min((gap(box, mx, my) for j, (mx, my) in enumerate(marks) if j != i), default=float("inf"))
                if ok and not near:
                    a, b = leader(t, renderer)
                    ok = not any(crosses(c, a, b) for j, c in enumerate(boxes) if j != i) and not any(crosses(c, a, b) for c in labels)
                if ok:
                    chosen = t
                    labels.append(box)
                    if not near:
                        lines.append(leader(t, renderer))
                    break
                t.remove()
            if chosen:
                break
        if chosen is None:
            dx, dy, ha, va = backup or NEAR[0]
            chosen = ax.annotate(text, (x, y), xytext=(dx, dy), textcoords="offset points", ha=ha, va=va, annotation_clip=False, zorder=6, bbox=PLATE, **style)
            labels.append(text_box(chosen, renderer).expanded(1.04, 1.08))
            print("label beside its marker but nearer another:" if backup else "label without a free place:", text)
        placed.append(chosen)
    return placed
