from pathlib import Path
from io import BytesIO
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from reportlab.lib.utils import simpleSplit
from fontTools.ttLib import TTFont as FT
from fontTools.pens.reportLabPen import ReportLabPen
from fontTools.pens.boundsPen import BoundsPen
import fitz, pandas as pd, numpy as np, os
from collections import Counter
from functools import lru_cache
from itertools import combinations

here = Path(__file__).resolve().parent
os.chdir(here)
fonts = Path(os.getenv("LIBERATION_FONTS", "/usr/share/fonts/truetype/liberation2"))
if not fonts.exists():
    fonts = Path("/usr/share/fonts/truetype/liberation")
for k, n in [("R", "Regular"), ("B", "Bold")]:
    pdfmetrics.registerFont(TTFont(k, str(fonts / f"LiberationSans-{n}.ttf")))
ft = FT(fonts / "LiberationSans-Bold.ttf")
gs = ft.getGlyphSet()


@lru_cache(None)
def glyph(ch):
    g = gs[ft.getBestCmap()[ord(ch)]]
    bp = BoundsPen(gs)
    g.draw(bp)
    path = c.beginPath()
    path.closePath = path.close
    pen = ReportLabPen(gs, path=path)
    g.draw(pen)
    return pen.path, bp.bounds


W = 180 * 72 / 25.4
navy = "#172F47"
ink = "#1E344B"
soft = "#4C6172"
teal = "#007974"
orange = "#BB501C"
pale = "#CAD7DF"
grid = "#E1E8ED"
blue = "#2269A5"
grey = "#697B8C"
logos = pd.read_csv("S19_logo.tsv", sep="\t")
assert np.allclose(logos.groupby(["group", "site", "offset"]).fraction.sum(), 1)
assert np.allclose(logos.n / logos.denominator, logos.fraction)


def begin(h):
    global H, buf, c, boxes
    H = h
    buf = BytesIO()
    c = canvas.Canvas(buf, pagesize=(W, H), invariant=True)
    boxes = []
    c.setLineCap(1)


def txt(x, y, s, sz=7.2, col=ink, b=False, align="l"):
    f = "B" if b else "R"
    a = pdfmetrics.stringWidth(s, f, sz)
    x -= a * {"l": 0, "c": 0.5, "r": 1}[align]
    assert x >= 4 and x + a <= W - 4, (x, x + a, s)
    boxes.append((fitz.Rect(x, y - 0.72 * sz, x + a, y + 0.14 * sz), s))
    c.setFillColor(HexColor(col))
    c.setFont(f, sz)
    c.drawString(x, H - y, s)


def line(x1, y1, x2, y2, col=pale, w=0.5):
    c.setStrokeColor(HexColor(col))
    c.setLineWidth(w)
    c.line(x1, H - y1, x2, H - y2)


def dot(x, y, r, col, empty=False):
    c.setFillColor(
        HexColor("white" if empty else col) if not empty else HexColor("#FFFFFF")
    )
    c.setStrokeColor(HexColor(col))
    c.setLineWidth(1.05 if empty else 0.4)
    c.circle(x, H - y, r, stroke=1, fill=1)


def rect(x, y, w, h, col):
    c.setFillColor(HexColor(col))
    c.rect(x, H - y - h, w, h, stroke=0, fill=1)


def label(x, y, s):
    txt(x, y, s, 8.5, navy, True)


def end():
    for (a, s), (b, t) in combinations(boxes, 2):
        if (a & b).get_area() > 0.15:
            raise ValueError((s, t, a, b))
    c.save()
    return fitz.open(stream=buf.getvalue(), filetype="pdf")


def para(s, x, y, wd, sz=7.1, step=9):
    for l in simpleSplit(s, "R", sz, wd):
        txt(x, y, l, sz)
        y += step
    return y


def aaColor(ch):
    if ch in "HKR":
        return blue
    if ch in "DE":
        return "#BB394C"
    if ch in "STGY":
        return teal
    if ch in "NQ":
        return "#794EA0"
    if ch == "C":
        return "#BC5414"
    return "#58697A"


def drawlogo(g, j, left, top, w=109, h=27):
    sub = logos[(logos.group == g) & (logos.site == j)]
    dx = w / 9
    rect(left + 4 * dx - 0.3, top - 1, dx + 0.6, h + 2, "#DFEFF2")
    for off, row in sub.groupby("offset"):
        x = left + (off + 4) * dx
        y = H - top - h
        for r in row.sort_values(["fraction", "amino_acid"]).itertuples():
            ch = r.amino_acid
            ht = h * r.fraction
            if ch != "-" and ht > 0.02:
                path, (x0, y0, x1, y1) = glyph(ch)
                c.saveState()
                c.setFillColor(HexColor(aaColor(ch)))
                c.translate(x + 0.62, y)
                c.scale((dx - 1.24) / (x1 - x0), ht * 0.985 / (y1 - y0))
                c.translate(-x0, -y0)
                c.drawPath(path, stroke=0, fill=1)
                c.restoreState()
            y += ht
    line(left, top + h + 0.6, left + w, top + h + 0.6, pale, 0.4)
