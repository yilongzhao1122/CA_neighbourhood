from draw import *
import draw as d
from pathlib import Path
from PIL import Image
import json

geo = Path(".")
out = Path(".")
pos = json.loads((geo / "pos.json").read_text())
begin(564)
mid = "#52687C"
gray = "#64788A"
teal = "#007975"
gold = "#A85B13"
plum = "#853BA4"
blue = "#23639A"
rule = "#C8D7DF"


def head(y, k, t):
    txt(10, y, k, 11, navy, True)
    txt(25, y, t, 9.6, navy, True)


def ruleline(y):
    line(11, y, 499, y, rule, 0.6)


head(15, "a", "Sequence motifs in BiomeMAG candidates matching PF00194")
txt(499, 15, "Pfam profile positions", 7.4, soft, False, "r")
loci = pd.read_csv("Fig2ab.csv").query("scope=='All'").set_index("group").loci
for i, key in enumerate(["alpha", "HHQ"]):
    top = 33 + i * 46
    q = logos[logos.group == key]
    txt(11, top + 8, ["α-CA candidates", "η-CA-like motif"][i], 8.2, navy, True)
    txt(11, top + 19, "{:,.0f} distinct domains".format(q.denominator.iloc[0]), 7, soft)
    txt(11, top + 29, f"{int(loci.loc[['α-CA', 'η motif'][i]]):,} loci", 7, soft)
    for j, left in enumerate([109, 242, 375]):
        dx = 123 / 9
        sub = q[q.site == j + 1]
        shade = (blue if i == 0 else plum) if j == 2 else mid
        txt(
            left + 61.5,
            top,
            ["His86", "His88", ["His111", "Gln111"][i]][j],
            7.7,
            shade,
            True,
            "c",
        )
        if j == 2:
            rect(left + 4 * dx, top + 3.9, dx, 28.8, ["#E1EFF7", "#F2E7F6"][i])
        for off, rows in sub.groupby("offset"):
            y = d.H - (top + 32)
            for row in rows.sort_values(["fraction", "amino_acid"]).itertuples():
                ht = row.fraction * 27.6
                ch = row.amino_acid
                if ht > 0.02 and ch != "-":
                    path, (x0, y0, x1, y1) = glyph(ch)
                    c = d.c
                    c.saveState()
                    c.setFillColor(HexColor(shade if off == 0 else mid))
                    c.translate(left + (off + 4) * dx + 0.6, y)
                    c.scale((dx - 1.2) / (x1 - x0), ht * 0.981 / (y1 - y0))
                    c.translate(-x0, -y0)
                    c.drawPath(path, stroke=0, fill=1)
                    c.restoreState()
                y += ht
        line(left, top + 32.45, left + 123, top + 32.45, pale, 0.43)
ruleline(121)
head(
    136,
    "b",
    "Modelled access paths in a β-carbonic anhydrase and a carbonyl sulfide hydrolase",
)
head(301, "c", "The active-site loop and C-terminal helix in two γ-class homologues")


def picture(s, k, left, top, width):
    p = geo / (s + "_" + k + ".png")
    w, h = Image.open(p).size
    h = width * h / w
    d.c.drawImage(str(p), left, d.H - top - h, width, h, mask="auto")
    return h


def anno(x, y, t, tx, ty, col=ink):
    w = pdfmetrics.stringWidth(t, "B", 7.05)
    stx = x + np.sign(tx - x) * min(abs(tx - x), w / 2 + 1)
    sty = y - 2.4 + np.sign(ty - y) * 3.5
    line(stx, sty, tx, ty, "#5F7684", 0.51)
    rect(x - w * 0.5 - 1, y - 6.05, w + 2, 7.6, "#FFFFFF")
    txt(x, y, t, 7.05, col, True, "c")


for i, (sid, n, descriptor) in enumerate(
    [
        ("1G5C", "Cab (β-CA)", "β-CA"),
        ("3VQJ", "COS hydrolase", ""),
        ("1QRM", "Cam (γ-CA)", "γ-CA"),
        ("9QEV", "γ-CaCA (low activity)", "Low CO₂ hydration activity"),
    ]
):
    if i < 2:
        continue
    x = 10 + 249 * (i % 2)
    y = [152, 317][i // 2]
    txt(x, y, n + "  ·  " + sid, 8.3, navy, True)
    desc = ["Dimer", "Tetramer", "Trimer", "Trimer"][i]
    txt(x + 237, y, desc, 7.35, soft, False, "r")
    line(x, y + 5, x + 239, y + 5, grid, 0.5)
    picture(sid, "all", x, y + 25, 93)
    ox = x + 93
    oy = y + 10
    ww = 148
    hh = picture(sid, "local", ox, oy, ww)

    def al(a, b, s, c, e, color=ink):
        anno(ox + a, oy + b, s, ox + c, oy + e, color)

    if i == 2:
        al(33, 31, "Zn", 60, 44)
        al(28, 71, "Glu62", 69, 61)
        al(101, 91, "Glu84", 79, 71)
        al(33, 106, "Acidic loop", 62, 92, gold)
        al(127, 15, "Asn202′", 89, 45)
    if i == 3:
        al(33, 31, "Zn", 60, 44)
        al(17, 86, "Short loop", 42, 65, gold)
        al(97, 91, "Val46", 73, 74)
        al(131, 15, "Tyr159′", 87, 46)
import csv

for i, (sid, name) in enumerate([("1G5C", "Cab (β-CA)"), ("3VQJ", "COS hydrolase")]):
    x = 11 + 159 * i
    txt(x, 152, name, 8.3, navy, True)
    txt(x + 148, 152, sid, 7.6, soft, False, "r")
    line(x, 157, x + 148, 157, grid, 0.5)
    h = picture(sid, "local", x, 160, 148)
    anno(x + 20, 222, "Zn", x + 52, 160 + h * 0.643)
    if i == 0:
        anno(x + 108, 196, "Access path", x + 74, 160 + h * 0.603, "#563780")
    else:
        anno(x + 32, 173, "Gly150–Pro158", x + 63, 181, gold)
        anno(x + 125, 179, "α5", x + 123, 195, teal)
txt(332, 152, "Radius along the access path", 8.3, navy, True)
line(332, 157, 499, 157, grid, 0.5)
txt(333, 170, "Radius (Å)", 7.1, soft)
X = lambda v: 357 + v * 10.65
Y = lambda v: 249 - (v - 1.2) * 55
for y in [1.2, 1.6, 2.0, 2.4]:
    line(X(0), Y(y), X(13), Y(y), grid, 0.45)
    txt(X(0) - 5, Y(y) + 2, "%0.1f" % y, 6.8, soft, False, "r")
for x in range(0, 13, 2):
    line(X(x), 249, X(x), 251, soft, 0.55)
    txt(X(x), 260, str(x), 6.8, soft, False, "c")
line(X(0), 249, X(13), 249, soft, 0.6)
line(X(0), Y(2.47), X(0), 249, soft, 0.6)
txt(426, 274, "Distance from modelled origin (Å)", 7.15, ink, False, "c")
for sid, col in [("1G5C", blue), ("3VQJ", "#AB551A")]:
    rows = list(
        csv.reader(
            open("output/" + sid + "_water_0.9_1/out/analysis/tunnel_profiles.csv"),
            skipinitialspace=True,
        )
    )
    assert rows[5][12] == "length" and rows[6][12] == "R"
    pts = [(X(float(a)), Y(float(b))) for a, b in zip(rows[5][13:], rows[6][13:])]
    for u, v in zip(pts, pts[1:]):
        line(*u, *v, col, 1.1)
    for p in pts:
        dot(*p, 1.15, col)
txt(384, 195, "Cab", 7.3, blue, True)
txt(418, 240, "COS hydrolase", 7.1, "#AB551A", True)

ruleline(288)
ruleline(456)
txt(
    11,
    471,
    "Supplementary Fig. 2 | Sequence motifs and structural features around the catalytic site",
    8.95,
    navy,
    True,
)
y = para(
    "a, Letter heights indicate residue frequencies in distinct candidate domains. Colour highlights the residue required at profile position 111. The motif alone does not establish η-CA identity.",
    11,
    483,
    488,
    7.15,
    8.65,
)
y = para(
    "b, Purple dots outline the highest-ranked CAVER path in each crystal structure. The α5 helix (teal) and Gly150–Pro158 loop (orange) flank the path in carbonyl sulfide (COS) hydrolase. Radii were sampled at 0.5 Å intervals from each optimised origin. The solvent boundary reached the Cab starting point, triggering CAVER’s origin protection. A different path definition reversed the ordering of minimum radii. These paths were not used to classify candidates. Dark spheres mark zinc.",
    11,
    y + 1,
    488,
    7.15,
    8.65,
)
y = para(
    "c, Orange highlights the loop near the zinc site and teal the C-terminal helix of the adjacent subunit. Primes denote residues from that subunit. Labels use PDB numbering. Each trimer is shown beside its zinc site. Local views share a scale within each pair.",
    11,
    y + 1,
    488,
    7.15,
    8.65,
)
print("last", y)
doc = end()
doc.set_metadata(
    {
        "title": "Supplementary Fig. 2 | Sequence motifs and structural features around the catalytic site"
    }
)
name = "BiomeMAG_FigS5_CAVER"
doc.save(str(out / (name + ".pdf")), garbage=4, deflate=True)
doc[0].get_pixmap(dpi=154).save("geoProof.png")
doc[0].get_pixmap(dpi=360).save(str(out / (name + ".png")))
