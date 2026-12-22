"""Rebuild Fig. 2 from the supplied plotted tables. No raw-genome resampling."""

from pathlib import Path
from io import BytesIO
import json, math, os
import numpy as np
import pandas as pd
import fitz
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle
from matplotlib.colors import LinearSegmentedColormap
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib import colors
from reportlab.pdfbase.pdfmetrics import stringWidth

ROOT = Path(__file__).resolve().parent
os.chdir(ROOT)
OUT = Path("export")
OUT.mkdir(exist_ok=True)


def source(name):
    return pd.read_csv(
        "data/" + name + ".csv", keep_default_na=False, float_precision="round_trip"
    )


ab = source("Fig2ab")


labels = ab[ab.scope == "All"].group.tolist()[1:]
hab = ["Marine", "Inland water", "Soil", "Engineered"]
scopes = hab + ["Bacteria", "Archaea"]


def per_scope(scope):
    return ab.loc[ab.scope == scope].set_index("group").loc[labels + ["Any group"]]


allrows = per_scope("All")
freq = np.column_stack([per_scope(h).percent for h in scopes])
assert len(labels) == 9 and allrows.loci.iloc[:-1].sum() == allrows.loci.iloc[-1]
assert allrows.full_catalogue_PCs.iloc[:-1].sum() == allrows.full_catalogue_PCs.iloc[-1]
np.testing.assert_allclose(ab.carriers / ab.screened * 100, ab.percent)
den = [int(per_scope(h).screened.iloc[0]) for h in scopes]
assert min(den) > 0
ratios = freq[:, :4] / freq[:, :4].mean(1, keepdims=True)
# Arrange the two rows of panels at their final physical size in PDF points.
W = 180 / 25.4 * 72
H = 400
mpl.rcParams.update(
    {
        "pdf.fonttype": 42,
        "lines.solid_capstyle": "butt",
        "patch.linewidth": 0,
        "pdf.compression": 9,
    }
)
fig = plt.figure(figsize=(W / 72, H / 72), layout="constrained")
fig.get_layout_engine().set(w_pad=0, h_pad=0, wspace=0, hspace=0)
grid = fig.add_gridspec(2, 2, width_ratios=[245, W - 245], height_ratios=[231, H - 231])
axes = []
for j in range(2):
    for k in range(2):
        ax = fig.add_subplot(grid[j, k])
        ax.set_axis_off()
        ax.set_xlim(*[(0, 245), (245, W)][k])
        ax.set_ylim(*[(231, 0), (H, 231)][j])
        axes.append(ax)
A, B, C, D = axes
fig.canvas.draw()
# Drawing coordinates in top-left origin points are shared with the label layer.
for ax in axes:
    x, y = ax.transData.transform((0, 0)) * 72 / fig.dpi
    assert abs(x) < 0.01 and abs(y - H) < 0.01
N = "#192E40"
Slate = "#40576B"
Blue = "#006DA7"
Terra = "#B4542E"
Muted = "#556877"
Pale = "#F2F4F7"
Light = "#D7DFE4"
Soft = "#E8EDF0"
Teal = "#167979"
White = "#FFFFFF"
Ink1 = "#345D7C"
Ink2 = "#B36137"
buf = BytesIO()
cv = Canvas(buf, pagesize=(W, H), invariant=1)
rects = []


def text(x, y, s, fs=6.5, c=N, align="left", bold=False, angle=0, group=""):
    s = str(s)
    face = "Helvetica-Bold" if bold else "Helvetica"
    w = stringWidth(s, face, fs)
    left = {"left": 0, "center": -w / 2, "right": -w}[align]
    cv.saveState()
    cv.translate(x, H - y)
    cv.rotate(angle)
    cv.setFont(face, fs)
    cv.setFillColor(colors.HexColor(c))
    cv.drawString(left, -fs * 0.337, s)
    cv.restoreState()
    # Rotated label corners in physical coordinates for collision testing
    t = np.deg2rad(angle)
    shape = np.array(
        [
            [left, -0.52 * fs],
            [left + w, -0.52 * fs],
            [left + w, 0.54 * fs],
            [left, 0.54 * fs],
        ]
    )
    rr = shape @ np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]]) + [x, y]
    rects.append((s, rr))


def ln(ax, x0, y0, x1, y1, c=Light, width=0.5, style="-", z=1):
    ax.plot([x0, x1], [y0, y1], c=c, lw=width, ls=style, zorder=z)


def patch(ax, x, y, w, h, c, z=0):
    ax.add_patch(Rectangle((x, y), w, h, facecolor=c, ec="none", zorder=z))


def dot(ax, x, y, diam, c, edge=None, width=0.45, z=4):
    ax.add_patch(
        Circle(
            (x, y), diam / 2, facecolor=c, edgecolor=edge or "none", lw=width, zorder=z
        )
    )


def heading(x, y, k, s):
    text(x, y, k, 9, N, bold=True)
    text(x + 12, y, s, 8, N, bold=True)


def cen(x, y, s, fs=6.5, c=N, b=False):
    text(x, y, s, fs, c, "center", b)


# a. Matched row positions and a count scale for each variable.
heading(
    9,
    11,
    "a",
    f"Candidate CA loci and protein clusters in {int(allrows.screened.iloc[-1]):,} MAGs",
)
heading(251, 11, "b", "Detection by habitat and taxonomic domain")
y0 = 65
pitch = 15.5
yc = lambda i: y0 + pitch * i
yline = yc(8) + pitch / 2
for i in [0, 1]:
    patch(A, 6, yc(i) - pitch / 2, 234, pitch, Pale)
for x, lab, n, c in [
    (67, "Candidate loci", 110679, Ink1),
    (187, "Protein clusters", 3080, Ink2),
]:
    cen(x, 32, lab, 7, c, True)
    cen(x, 45, f"{n:,}", 8, c, True)
cent = 130
left = cent - 29
right = cent + 29
for offset, sign, length, maximum, field, cl in [
    (left, -1, 69, 5, "loci", Ink1),
    (right, 1, 58.5, 3.25, "full_catalogue_PCs", Ink2),
]:

    def xpos(v):
        return offset + sign * length * np.log10(v) / maximum

    for power in range(int(maximum) + 1):
        px = xpos(10**power)
        ln(A, px, y0 - pitch * 0.48, px, yline, Light, 0.4)
        ln(A, px, yline, px, yline + 2, Muted, 0.5)
        tick = ["1", "10", "100", "1k", "10k", "100k"][power]
        cen(px, yline + 8, tick, 6.5, Muted)
    ln(A, offset, yline, xpos(10**maximum), yline, Muted, 0.48)
    for i, n in enumerate(allrows[field].iloc[:9]):
        y = yc(i)
        xx = xpos(n)
        patch(A, min(xx, offset), y - 3.7, abs(offset - xx), 7.4, cl, 3)
        w = stringWidth(f"{n:,}", "Helvetica-Bold" if i < 2 else "Helvetica", 6.8)
        patch(
            A,
            xx + 1.95 if sign > 0 else xx - 4 - w,
            y - 4,
            w + 2.05,
            8,
            Pale if i < 2 else White,
            4,
        )
        text(
            xx + sign * 3,
            y,
            f"{n:,}",
            6.8,
            cl,
            "right" if sign == -1 else "left",
            i < 2,
        )
for i, s in enumerate(labels):
    cen(cent, yc(i), s, 6.8, N, i < 2)
cen(127, 220, "Counts on logarithmic scales", 7, Slate)
# b. The domains are a separate, overlapping sample, so the habitat colour scale
# never uses the two GTDB columns or the full-catalogue percentage.
x0 = 327
cx = [x0 + i * pitch + (9 if i >= 4 else 0) for i in range(6)]
split = (cx[3] + cx[4]) * 0.5
cen(284, 43, "Screening", 6.5, Muted, True)
cen(284, 51, "group", 6.5, Muted, True)
for x, lab in zip(cx, scopes):
    text(x - 1.5, 54, lab, 6.5, Slate, "left", False, 58)
ln(B, split, 57, split, yc(9) + 7, "#94A4B0", 0.6, (0, (2, 2)))
ln(B, 423, 57, 423, yc(9) + 7, Light, 0.55)
cen(452, 38, "All MAGs", 7, N, True)
cen(452, 49, "Detected (%)", 6.5, Muted)
for x in cx:
    ln(B, x, y0 - 6, x, yc(9) + 6, Soft, 0.36)
cm = LinearSegmentedColormap.from_list(
    "habitat", ["#136C9F", "#7AB3D2", "#F4F6F7", "#E6A584", "#AD462C"]
)


def diam(v):
    return max(3.0, 13.5 * math.sqrt(v / 45.0))


for i, (s, arr) in enumerate(zip(labels + ["Any group"], freq)):
    y = yc(i)
    ln(B, 320, y, 414, y, Soft, 0.4)
    text(313, y, s, 6.8, N, "right", i == 9)
    if i == 9:
        ln(B, 251, yline, 495, yline, "#9DADB9", 0.55)
    for j, (x, v) in enumerate(zip(cx, arr)):
        if v == 0:
            ln(B, x - 1.6, y, x + 1.6, y, "#75838B", 0.7, z=4)
        else:
            col = (
                cm(float(np.clip(0.5 + np.log2(ratios[i, j]) / 4, 0, 1)))
                if j < 4
                else "#95A9B7"
            )
            dot(B, x, y, diam(v), col, Slate, 0.47)
    text(463, y, f"{allrows.percent.iloc[i]:.2f}", 6.8, N, "right", i == 9)
# Adjacent keys, separate from the matrix.
text(251, 222, "MAGs (%)", 6.5, Muted, bold=True)
for x, v in [(291, 3), (316, 15), (344, 40)]:
    dot(B, x, 222, diam(v), "#F6F9FA", Slate, 0.5)
    text(x + diam(v) * 0.5 + 2.3, 222, str(v), 6.5, Slate)
text(369, 222, "–  None", 6.5, Muted)
# Make a labelled colour legend vertically alongside the grid.

for k in range(96):
    patch(B, 477, 72 + k * 0.88, 5, 1.15, cm((95 - k) / 95))
for i, s in enumerate(["≥4×", "2×", "1×", "0.5×", "≤0.25×"]):
    text(484, 72 + 21 * i, s, 6.5, Muted)
cen(486, 179, "Habitat", 6.5, Slate)
cen(486, 187, "vs mean", 6.5, Slate)
dot(B, 409, 222, 5.4, "#95A9B7", Slate, 0.5)
text(415, 222, "GTDB MAGs", 6.5, Muted)
# All typography is live PDF text. Standard Helvetica uses Symbol for Greek.
cv.showPage()
cv.save()
shapes = BytesIO()
fig.savefig(shapes, format="pdf", transparent=True)
plt.close(fig)
vec = fitz.open(stream=shapes.getvalue(), filetype="pdf")
typepage = fitz.open(stream=buf.getvalue(), filetype="pdf")
tree = fitz.open("data/Panel_e.pdf")


def overlaps(a, b):
    for shape in (a, b):
        for j in (0, 1):
            line = shape[j + 1] - shape[j]
            axis = np.array([-line[1], line[0]])
            if (a @ axis).max() <= (b @ axis).min() or (b @ axis).max() <= (
                a @ axis
            ).min():
                return False
    return True


clashes = []
for i, (s, r) in enumerate(rects):
    if not s:
        continue
    if r[:, 0].min() < 0 or r[:, 0].max() > W or r[:, 1].min() < 0 or r[:, 1].max() > H:
        clashes.append(("outside", s))
    for t, v in rects[:i]:
        if t and overlaps(r, v):
            clashes.append((s, t))
print("Text conflicts", clashes)
doc = fitz.open()
# A 48-point change of placement leaves the raster sampling grid of e unchanged.
shift = 448 - H
p = doc.new_page(width=W, height=H + 352)
p.show_pdf_page(fitz.Rect(0, 0, W, H), vec, 0)
p.show_pdf_page(fitz.Rect(0, 0, W, H), typepage, 0)
p.show_pdf_page(fitz.Rect(0, H, W, H + 352), tree, 0, clip=fitz.Rect(0, 448, W, 800))
doc.set_metadata(
    {
        "title": "Fig. 2 | Detection and protein cluster richness of candidate carbonic anhydrases",
        "subject": "BiomeMAG",
    }
)
fname = OUT / "BiomeMAG_Fig2.pdf"
doc.save(fname, garbage=4, deflate=True)

from diversity import draw

draw(doc, OUT, hab, den[:4], int(allrows.screened.iloc[-1]))
