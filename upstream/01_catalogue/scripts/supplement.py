"""Habitat comparisons and two independent choices of representative genomes."""

from shared import *
from matplotlib.patches import Patch

navy = "#234D7E"
rust = "#BD5A2A"
teal = "#28888B"
from matplotlib.path import Path
from matplotlib.patches import PathPatch
from matplotlib.colors import LinearSegmentedColormap
from scipy.stats import gaussian_kde

navy = "#244C76"
teal = "#11817C"
orange = "#CB5829"
pale = "#E0E7EC"
grey = "#566D80"
deep = "#172F46"


def rect(c, x, y, w, h, color, **kw):
    c.ax.add_patch(Rectangle((x, y), w, h, fc=color, ec=kw.pop("ec", "none"), **kw))


def txt(c, x, y, s, ha="left", sz=6.8, col=INK, bold=False, **kw):
    c.note(x, y, s, sz, ha, "bold" if bold else "normal", col, zorder=10, **kw)


def line(c, x, y, xx, yy, col=pale, width=0.55, **kw):
    c.ax.plot([x, xx], [y, yy], lw=width, c=col, solid_capstyle="butt", **kw)


def point(c, x, y, col, m="o", size=4, face=None, **kw):
    c.ax.plot(x, y, m, ms=size, mec=col, mew=0.75, mfc=face or col, zorder=6, **kw)


def band(c, x1, y1, x2, y2, h, col, alpha=1, z=1, bend=0.43):
    b = (x2 - x1) * bend
    p = Path(
        [
            (x1, y1),
            (x1 + b, y1),
            (x2 - b, y2),
            (x2, y2),
            (x2, y2 + h),
            (x2 - b, y2 + h),
            (x1 + b, y1 + h),
            (x1, y1 + h),
            (x1, y1),
        ],
        [1, 4, 4, 4, 2, 4, 4, 4, 79],
    )
    c.ax.add_patch(PathPatch(p, fc=col, ec="none", alpha=alpha, zorder=z))


def swatch(c, x, y, clr, title, sz=6.5):
    rect(c, x, y - 1, 2.7, 2, clr)
    txt(c, x + 4, y, title, sz=sz)


def S1a(c):
    c.title("Assembly filtering and habitat assignment", 8.1)
    count = tab("flow_totals").set_index("stage").records.to_dict()
    start = 17
    sc = 37.4 / count["Input assemblies"]
    nodes = [
        (10, "Input assemblies", "Input"),
        (44, "Passed QC", "Passed QC"),
        (78, "Released", "Released"),
        (112, "Included", "Environmental"),
    ]
    for j, (x, k, lab) in enumerate(nodes):
        txt(c, x + 1.5, 9.4, lab, "center", 6.88, deep, True)
        txt(c, x + 1.5, 13.55, f"{count[k]:,}", "center", 7.32, deep, True)
        rect(c, x, start, 3, sc * count[k], navy, zorder=6)
        if j:
            xp = nodes[j - 1][0] + 3
            band(
                c,
                xp,
                start,
                x,
                start,
                sc * count[k],
                ["", "#BBD2E4", "#94B8D4", "#749CBD"][j],
            )
    for x, key, from_key, desc, yy in [
        (44, "Failed QC", "Passed QC", "Failed QC", 53.8),
        (78, "Removed by dRep", "Released", "Removed by dRep", 50.6),
    ]:
        band(c, x - 31, start + count[from_key] * sc, x, yy, count[key] * sc, "#D3DDE5")
        rect(c, x, yy, 3, count[key] * sc, "#98AAB9", zorder=6)
        txt(c, x + 1.5, 59.3, desc, "center", 6.56, grey)
        txt(c, x + 1.5, 62.9, f"{count[key]:,}", "center", 6.78, deep, True)
    offset = start + count["Included"] * sc
    for cat, y, co in [("Excluded", 43.5, "#A3B2BE"), ("Pending", 56.35, "#DB944C")]:
        h = sc * count[cat]
        band(c, 81, offset, 112, y, h, co, 0.59)
        rect(c, 112, y, 3, h, co, zorder=5)
        txt(c, 117.2, y + h / 2 - 1.4, cat, sz=6.46, col=grey)
        txt(c, 117.2, y + h / 2 + 1.95, f"{count[cat]:,}", "left", 6.65, deep, True)
        offset += h
    assert abs(offset - start - count["Released"] * sc) < 1e-7
    txt(c, 147.3, 10.4, "Habitat", "left", 6.95, deep, True)
    txt(c, 181, 10.4, "MAGs", "right", 6.95, deep, True)
    yy = start
    for j, (cat, co) in enumerate(COL.items()):
        h = sc * count[cat]
        pos = 16.8 + 8.03 * j
        band(c, 115, yy, 143.2, pos, h, co, 0.65)
        rect(c, 143.2, pos, 2.7, h, co, zorder=5)
        txt(c, 147.6, pos + h / 2, cat, sz=6.6)
        txt(c, 181, pos + h / 2, f"{count[cat]:,}", "right", 6.88, deep, True)
        yy += h
    assert abs(yy - start - count["Included"] * sc) < 1e-7
    line(c, 146.8, 59.65, 181, 59.65, "#BBC8D2")
    txt(c, 147.6, 62.85, "Assigned", "left", 6.65, deep, True)
    txt(
        c,
        181,
        62.85,
        f"{count['Included'] - count['Unclassified']:,}",
        "right",
        6.8,
        deep,
        True,
    )
