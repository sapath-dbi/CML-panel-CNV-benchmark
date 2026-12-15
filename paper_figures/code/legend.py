from matplotlib.lines import Line2D

from data import GROUPS, INK, TOOLS


def group_legend(fig, callers, x, y, ncols, layout="row", gap=0.03, ms=8, fontsize=9.5, wrap=False):
    renderer = fig.canvas.get_renderer()
    order = {label: i for i, (_, label) in enumerate(TOOLS)}
    callers = sorted(callers, key=lambda c: order.get(c[1], len(order)))
    legends = []
    for (name, col), n in zip(GROUPS, ncols):
        handles = [Line2D([], [], marker=m, ls="", color=c, mec="white", mew=0.6, ms=ms, label=label) for _, label, c, m in callers if c == col]
        if not handles:
            continue
        leg = fig.legend(handles=handles, title=name.replace(" read-depth", "\nread-depth") if wrap else name, loc="upper left", bbox_to_anchor=(x, y), ncol=min(n, len(handles)), frameon=False, fontsize=fontsize, alignment="left",
                         borderpad=0, borderaxespad=0, columnspacing=1.2, handletextpad=0.3, labelspacing=0.45, labelcolor=INK,
                         title_fontproperties=dict(weight="bold", size=fontsize))
        leg.get_title().set_color(INK)
        legends.append(leg)
    boxes = [leg.get_window_extent(renderer).transformed(fig.transFigure.inverted()) for leg in legends]
    if layout == "row":
        left = x - (sum(b.width for b in boxes) + gap * (len(boxes) - 1)) / 2
        for leg, b in zip(legends, boxes):
            leg.set_bbox_to_anchor((left, y), transform=fig.transFigure)
            left += b.width + gap
        return y - max(b.height for b in boxes)
    top = y
    for leg, b in zip(legends, boxes):
        leg.set_bbox_to_anchor((x, top), transform=fig.transFigure)
        top -= b.height + gap
    return top + gap
