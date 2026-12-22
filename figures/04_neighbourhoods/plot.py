"""Figure 4 and Supplementary Figures 6–11. Coordinates in points from the upper left."""

from pathlib import Path
import os, sys, math

os.chdir(Path(__file__).resolve().parent)
import numpy as np, pandas as pd
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Polygon
from matplotlib.colors import LinearSegmentedColormap
import fitz
from scipy.interpolate import PchipInterpolator
from Bio import Phylo
import matplotlib.ticker as ticks

p = Path("data")
o = Path("result")


def t(n, r=p):
    return pd.read_table(r / (n + ".tsv"))


mpl.rcParams.update(
    {
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "font.family": "Liberation Sans",
        "font.size": 7.1,
        "axes.linewidth": 0.55,
        "xtick.major.size": 2,
        "ytick.major.size": 2,
        "xtick.major.width": 0.45,
        "ytick.major.width": 0.45,
        "xtick.major.pad": 2,
        "ytick.major.pad": 2,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.labelpad": 2.5,
        "axes.labelcolor": "#1a2129",
        "svg.fonttype": "none",
    }
)
W = 510.24
ink = "#151d23"
muted = "#44535e"
blue = "#357fae"
green = "#179779"
orange = "#d36c16"
grey = "#d9d9d6"
cyan = "#029ed3"
dark = "#104379"
red = "#d54f26"
gold = "#f1b63f"
rub = "#e79000"
shell = "#ffe04d"
colors = [
    "#666666",
    "#2882b9",
    "#fb6520",
    "#a4af00",
    "#b95435",
    "#cd38a1",
    "#008875",
    "#cc6900",
    "#00ac79",
]
groups = [
    "alpha",
    "beta",
    "gamma",
    "delta",
    "zeta",
    "theta_LCIB",
    "iota_MICAH",
    "iota_LCIP",
    "HHQ",
]
names = [
    "α-CA",
    "β-CA",
    "γ-CA",
    "δ-like",
    "ζ-like",
    "θ/LCIB-like",
    "ι (PF27546)",
    "ι (LCIP63)",
    "η motif",
]


def fig(h):
    global f, H, A
    H = h
    f = plt.figure(figsize=(W / 72, H / 72))
    A = f.add_axes([0, 0, 1, 1])
    A.set(xlim=(0, W), ylim=(H, 0))
    A.axis("off")


shift = 0


def ax(x, y, w, h):
    return f.add_axes([x / W, 1 - (y + shift + h) / H, w / W, h / H])


def txt(x, y, s, size=7.2, b=False, c=ink, ha="left", it=False, **kw):
    return A.text(
        x,
        y + shift,
        s,
        ha=ha,
        va="center",
        fontsize=size,
        fontweight="bold" if b else "normal",
        color=c,
        fontstyle="italic" if it else "normal",
        **kw,
    )


def panel(x, y, k, title, s=9):
    txt(x, y, k, 11, True)
    txt(x + 14, y + 0.3, title, s, True)


def line(x, y, u, v, c=muted, lw=0.5, **kw):
    A.plot([x, u], [y + shift, v + shift], color=c, lw=lw, **kw)


def box(x, y, w, h, c, ec="none", lw=0.4):
    A.add_patch(Rectangle((x, y + shift), w, h, fc=c, ec=ec, lw=lw))


def key(x, y, c, text, size=7):
    box(x, y - 3.1, 6.2, 6.2, c, ink)
    txt(x + 9, y, text, size)


def arrow(x, y, w, sg, c, h=7, hd=4, lw=0.42):
    d = min(hd, w * 0.48)
    u = x + w if sg else x
    v = x if sg else x + w
    z = u - d if sg else u + d
    A.add_patch(
        Polygon(
            [(v, y - h / 2), (z, y - h / 2), (u, y), (z, y + h / 2), (v, y + h / 2)],
            fc=c,
            ec="#282e30",
            lw=lw,
            joinstyle="round",
            zorder=3,
        )
    )


def save(name):
    f.savefig(o / (name + ".pdf"), metadata={"Creator": "BiomeMAG", "Title": name})
    plt.close(f)


counts = t("Supplementary_Table_2_group_counts").set_index("stratum")
S = t("Supplementary_Table_3_enriched_arrangements")
X = t("Examples").query("example <= 6").set_index("example")
fig(810)
panel(3, 8, "a", "Flanking arrangements by CA screening group", 8.7)
panel(266, 8, "b", "Taxonomic breadth of enriched arrangements", 8.7)
sp = t("span")
x0 = 60
dx = 21.95
for i, g in enumerate(groups):
    sub = sp[sp.group == g]
    x = x0 + i * dx
    for r in sub.itertuples():
        y = 66 - r.span * 2.21
        box(x - 9.6, y - 0.77, 18.9 * r.n / sub.n.max(), 1.54, colors[i])
for num in [0, 5, 10, 15, 20]:
    txt(44, 66 - num * 2.21, str(num), 6.1, ha="right")
txt(18, 42, "Tested\nspan\n(ORFs)", 7.1, ha="center")
for y, h in [(18, 48), (74, 48), (132, 44)]:
    box(48, y, 199, h, "none", ink, 0.55)

txt(19, 98, "Enriched\n(%)", 7.1, ha="center")
txt(19, 154, "Tests\n(log₁₀)", 7.1, ha="center")
for n in [0, 6, 12]:
    txt(44, 122 - 32 * n / 12, str(n), 6.3, ha="right")
for n in [0, 3, 6]:
    txt(44, 176 - n * 4.5, str(n), 6.3, ha="right")
for i, g in enumerate(groups):
    x = x0 + dx * i
    r = counts.loc[g]
    for base, value, num, scale, unit in [
        (122, 100 * r.by05 / r.tests, r.by05, 32 / 12, "%"),
        (176, math.log10(r.tests), r.tests, 4.5, ""),
    ]:
        h = scale * value
        box(x - 7.9, base - h, 15.8, h, blue)
        txt(x, base - 12 - h, f"{value:.2f}{unit}", 6.05, True, ha="center")
        txt(x, base - 5 - h, f"({num:,.0f})", 5.9, ha="center")
    A.text(
        x + 3,
        180,
        names[i],
        fontsize=6.9,
        ha="right",
        va="top",
        rotation=35,
        color=ink,
        rotation_mode="anchor",
    )
# b. Use 1+n to include small integer counts. Right marginal is monotone interpolation through the empirical tail at integer n.
b = ax(297, 25, 149, 149)
bb = ax(456, 25, 46, 149)
yy = lambda y: np.log10(1 + np.array(y))
for i, g in enumerate(groups):
    v = S[S.group == g]
    b.scatter(-np.log10(v.BY), yy(v.genera), s=0.65, alpha=0.55, lw=0, c=colors[i])
for u in [b, bb]:
    u.set_ylim(yy(0.8), yy(174))
    u.set_yticks(
        yy([1, 2, 5, 10, 20, 50, 100]), ["1", "2", "5", "10", "20", "50", "100"]
    )
    u.set_axisbelow(True)
    u.grid(axis="y", lw=0.35, color="#d8dfe2")
    u.axhline(yy(2), lw=0.6, c="#e58591", zorder=0)
b.set_xlim(-4, 194)
b.set_xticks([0, 45, 90, 135, 180])
b.set_xlabel("Enrichment, −log₁₀(q)", fontsize=7.6)
b.set_ylabel("Named genera per arrangement", fontsize=7.4)
for i, r in X.iterrows():
    x = -math.log10(r.BY)
    y = yy(r.genera)
    c = colors[groups.index(r.group)]
    b.scatter([x], [y], s=10, c=c, lw=0)
    lbl = [
        "Rubisco–shell",
        "SbtA–PII",
        "CynR–cyanase",
        "IVD–AceK",
        "MAT–PEPCK",
        "Phosphate transport",
    ][i - 1]
    tx, ty = [(174, 136), (86, 81), (51, 4.0), (186, 30), (57, 13), (35, 1.24)][i - 1]
    b.annotate(
        f"{i}  {lbl}",
        xy=(x, y),
        xytext=(tx, yy(ty)),
        ha="right" if i in (1, 4) else "left",
        va="center",
        fontsize=6.6,
        color=c,
        arrowprops={
            "arrowstyle": "-",
            "color": c,
            "lw": 0.52,
            "shrinkA": 1,
            "shrinkB": 1,
        },
    )
v = t("Fig4b_curve", o)
grid = np.linspace(yy(1), yy(129), 800)
tail = PchipInterpolator(yy(v.g), v.pct)(grid)
bb.fill_betweenx(grid, 0, tail, color="#d5e7ee")
bb.plot(tail, grid, color="#235e7a", lw=1.1)
bb.tick_params(axis="y", left=False, labelleft=False)
bb.set_xlim(0, 101)
bb.set_xticks([0, 50, 100])
bb.set_xlabel("Share (%)", fontsize=7)
bb.scatter([v.pct[1]], [yy(2)], color=ink, s=7)
bb.text(48, yy(2.4), f"{v.pct[1]:.1f}%", fontsize=6.65)
txt(
    269,
    203,
    f"Median, {S.genera.median():g} genus   ·   Interquartile range, {S.genera.quantile(0.25):g}–{S.genera.quantile(0.75):g}   ·   Maximum, {S.genera.max():g}",
    7.4,
)
txt(
    269,
    215,
    "Right, share spanning at least the indicated number of genera.",
    7.1,
    c=muted,
)
reg = t("regions")


def gene_row(i, y):
    r = X.loc[i]
    broad = f"{int(r.anchors_with_pattern)} loci   ·   " + (
        f"{int(r.genera)} genera" if i != 6 else "1 named genus"
    )
    tag = [
        "α-Carboxysome",
        "Bicarbonate uptake",
        "Cyanate degradation",
        "IVD-like and AceK-like",
        "MAT-like and PEPCK-like",
        "Phosphate transport",
    ][i - 1]
    txt(8, y - 18, f"{i}    {tag}", 7.95, True)
    txt(501, y - 18, broad, 7.8, True, ha="right")
    if i == 5:
        txt(157, y - 18, "γ-CA candidates   ·   ORF ranks only", 7.2, c=muted)
        for j, (label, c) in enumerate(
            zip(
                ["γ-CA  (0)", "MAT-like  (+1)", "PEPCK-like  (+2)"],
                [cyan, "#826391", "#695686"],
            )
        ):
            x = 135 + j * 83
            arrow(x, y, 72, j != 1, c, 7.6)
            txt(x + 36, y - 8, label, 7.15, ha="center")
        txt(8, y, "Schematic", 7.0, True)
        txt(396, y, "Lengths not to scale", 7.0, c=muted)
        return
    q = reg[reg.example == i]
    u = q.iloc[0]
    txt(146, y - 18, u.genus, 7.5, it=True)
    txt(229, y - 18, u.contig, 7.15, c=muted)
    roles = {
        1: {
            -3: (rub, "Rubisco LSU (−3)"),
            0: (cyan, "CsoSCA"),
            3: (shell, "Shell (+3)"),
        },
        2: {
            0: (cyan, "β-CA"),
            1: ("#c60f63", "SbtA-like (+1)"),
            2: ("#ae71a2", "PII-like (+2)"),
        },
        3: {
            -1: ("#97ac46", "CynR-like (−1)"),
            0: (cyan, "β-CA"),
            1: ("#28ab87", "Cyanase-like (+1)"),
        },
        4: {
            -1: (dark, "IVD-like (−1)"),
            0: (cyan, "β-CA"),
            1: (red, "AceK-like (+1)"),
            2: (gold, "K00626 (+2)"),
        },
        6: {
            -9: ("#235759", "Permease (−9)"),
            -7: ("#16667c", "ATPase (−7)"),
            0: (cyan, "ι-like (PF27546)"),
        },
    }[i]
    start = q.start.min()
    end = q.end.max()
    scale = 492 / (end - start + 1)
    xp = lambda z: 8 + (z - start) * scale
    line(8, y, 500, y, "#a6adb1", 0.75)
    po = []
    for a in q.itertuples():
        c = roles.get(a.position, (grey, ""))[0]
        arrow(xp(a.start), y, (a.end - a.start + 1) * scale, a.cooriented, c, 6.6, 3.6)
        if a.position in roles:
            po.append([xp((a.start + a.end) * 0.5), roles[a.position][1]])
    for j, (vx, n) in enumerate(po):
        x = np.mean([v[0] for v in po]) + (j - (len(po) - 1) / 2) * 59
        if i == 6:
            x = [45, 119, po[-1][0]][j]
        line(vx, y - 3.5, x, y - 6.25, "#303038", 0.45)
        txt(x, y - 9, n, 6.85, ha="center")
    line(8, y + 5, 500, y + 5)
    for g in np.arange(math.ceil((start + 360) / 5000) * 5000, end - 350, 5000):
        x = xp(g)
        line(x, y + 5, x, y + 6.5)
        txt(x, y + 10, f"{g:,.0f}", 6.35, ha="center")


panel(3, 233, "c", "Carbon fixation, bicarbonate uptake and cyanate degradation")
key(359, 233, cyan, "CA candidate")
key(431, 233, grey, "Other gene")
for i in [1, 2, 3]:
    gene_row(i, 265 + 40 * (i - 1))
panel(3, 372, "d", "Candidate links to carbon metabolism and phosphate transport")
txt(501, 372, "Contig coordinates (bp)", 7.2, c=muted, ha="right")
for i in [4, 5, 6]:
    gene_row(i, [405, 446, 478][i - 4])
# Fig. 4e. Ordered, aligned rows derived from the Fig. 5 design of Rodríguez del Río et al.
panel(
    3,
    510,
    "e",
    "Flanking families without KO or Pfam assignments in recurrent arrangements",
    8.8,
)
U = t("Fig4e_arrangements", o)
J = t("Fig4e_rows", o).fillna({"confirmed_phyla": ""})
key(9, 526, orange, "Upstream")
key(67, 526, green, "Downstream")
line(134, 526, 151, 526, ink, 0.6)
A.scatter([142.5], [526], s=6, c=ink)
txt(156, 526, "Median and range", 7.1)
txt(501, 526, "Each row represents one flanking family", 7.25, c=muted, ha="right")
top = 552
ht = 196
w = 177
u = ax(33, top, w, ht)
u.set_ylim(74.5, 0.5)
u.set_yticks([1, 10, 20, 30, 40, 50, 60, 70, 74])
u.tick_params(labelsize=7)
u.set_xscale("log")
u.set_xlim(0.027, 4.1)
u.set_xticks(
    [0.03, 0.05, 0.1, 0.2, 0.5, 1, 2, 3.5],
    ["0.03", "0.05", "0.1", "0.2", "0.5", "1", "2", "3.5"],
)
u.xaxis.set_minor_locator(ticks.NullLocator())
u.set_ylabel("Flanking family (rank)", fontsize=7.55)
u.grid(axis="x", lw=0.32, color="#d8dfe2")
u.set_axisbelow(True)
txt(33 + w / 2, 541, "Enrichment relative to matched controls", 7.75, True, ha="center")
gx = 33 + w + 13
gw = 70
txt(gx + gw / 2, 541, "CA screening group", 7.6, True, ha="center")
ca_order = [1, 0, 2, 6]
for k, i in enumerate(ca_order):
    txt(gx + gw * (k + 0.5) / 4, 756, ["β", "α", "γ", "ι"][k], 7.7, True, ha="center")
    txt(
        gx + gw * (k + 0.5) / 4,
        767,
        "(" + str((J.group == groups[i]).sum()) + ")",
        6.95,
        ha="center",
    )
ph = ["Pseudomonadota", "Bacteroidota", "Halobacteriota", "Bacillota"]

# A missing link gives no evidence for absence from a habitat or a phylum.
links = t("Fig4e_traced_matches", o).merge(
    pd.read_table(p / "catalogue.tsv.gz", usecols=["mag_key", "habitat4"]),
    on="mag_key",
    validate="many_to_one",
    how="left",
)
assert links.habitat4.notna().all()
tracks = [
    (305, 93, "MAG phylum", "phylum", ph, "#126357"),
    (
        410,
        92,
        "Sampling habitat",
        "habitat4",
        ["Marine", "Inland water", "Soil", "Engineered"],
        "#59629e",
    ),
]
for x, w, title, field, cats, colour in tracks:
    txt(x + w / 2, 541, title, 7.6, True, ha="center")
    for j, label in enumerate(cats):
        txt(
            x + w * (j + 0.5) / len(cats),
            756,
            label,
            6.8,
            ha="right",
            rotation=38,
            rotation_mode="anchor",
        )
for r in J.itertuples():
    c = orange if r.side == "upstream" else green
    vals = U.loc[U.family == r.family, "difference_pp"].unique()
    u.plot([r.lo, r.hi], [r.row] * 2, color=ink, lw=0.48)
    u.scatter(vals, [r.row] * len(vals), c=c, s=5.25, lw=0, zorder=3)
    u.scatter([r.median_pp], [r.row], s=1.9, lw=0, c="black", zorder=4)
    yy = top + ht * (r.row - 1) / 74
    for k, i in enumerate(ca_order):
        box(
            gx + k * gw / 4,
            yy,
            gw / 4 - 0.85,
            ht / 74 - 0.18,
            colors[i] if groups[i] == r.group else "#edf1f3",
        )

    records = links[links.family == r.family]
    for x, w, title, field, cats, colour in tracks:
        vals = set(records[field].dropna())
        for j, category in enumerate(cats):
            fill = (
                "#c7cdd2"
                if records.empty
                else colour
                if category in vals
                else "#f3f5f5"
            )
            box(
                x + w * j / len(cats), yy, w / len(cats) - 0.8, ht / len(J) - 0.18, fill
            )
        if records[field].isna().any():
            box(x - 4, yy, 2, ht / len(J) - 0.18, ink)
    if r.row % 10 == 0 and r.row < len(J):
        line(33, yy + ht / len(J), 501, yy + ht / len(J), "#d2d8dc", 0.36)
u.set_xlabel("Matched frequency difference, Δ (percentage points)", fontsize=7.25)
key(8, 782, "#126357", "Phylum")
key(51, 782, "#c7cdd2", "No MAG linked")
key(123, 782, ink, "Includes a MAG of unknown phylum")
txt(
    8,
    799,
    f"Linked MAGs were available for {links.family.nunique()} of {len(J)} families. Coloured cells indicate presence. Blank cells do not establish absence.",
    7.15,
    c=muted,
)
save("Figure4")
# CsoSCA and IVD–AceK diagrams share a common ORF-rank coordinate system.
ch = t("clinker_examples")
ln = t("clinker_links")
orf = t("clinker_ORFs")


def cl(kind, y, k):
    ca = kind == "carboxysome"
    q = ch[ch.panel == kind]
    q0 = orf[orf.panel == kind]
    ln0 = ln[(ln.panel == kind) & (ln["print"] == True) & (ln.identity >= 0.3)]
    if ca:
        panel(
            4, y, k, "CsoSCA in five of the 129 matching genera and two comparison MAGs"
        )
    cm = {
        "CsoSCA": cyan,
        "beta": cyan,
        "rbcL": rub,
        "shell": shell,
        "AceK": red,
        "dehydrogenase": dark,
        "other": "white",
        "K00626": gold,
    }
    for x, t0, label in (
        [
            (6, "rbcL", "Rubisco large subunit"),
            (94, "CsoSCA", "CsoSCA"),
            (145, "shell", "Shell protein"),
            (214, "other", "Other ORF"),
        ]
        if ca
        else [
            (6, "dehydrogenase", "IVD-like"),
            (54, "beta", "β-CA"),
            (91, "AceK", "AceK-like"),
            (148, "K00626", "K00626"),
            (199, "other", "Other ORF"),
        ]
    ):
        key(x, y + 16, cm[t0], label)
    txt(285, y + 16, "Amino acid identity (%)", 7.2)
    txt(367, y + 16, "30", 6.7)
    cmap = LinearSegmentedColormap.from_list("ribbon", ["#eff6f8", "#77b3c5"])
    for j in range(80):
        box(379 + j * 1.4, y + 13, 1.48, 6, cmap(j / 79))
    txt(495, y + 16, "100", 6.7)
    txt(6, y + 32, "MAG genus", 7.2, True)
    txt(93, y + 32, "Match", 7, True, ha="center")
    txt(476, y + 32, "Shell ranks" if ca else "K00626 rank", 7.0, True, ha="center")
    step = 16.5 if ca else 17.5
    radius = 6
    dx = 25.6
    xx = lambda i: 279 + i * dx
    yy1 = lambda r: y + 48 + step * (r - 1)
    for a0 in range(-radius, radius + 1):
        txt(
            xx(a0),
            y + 32,
            (f"{a0:+d}" if a0 else "0").replace("-", "−"),
            7,
            not a0,
            ha="center",
        )
    k06 = t("all_K00626").set_index("row_no")
    for r in q.itertuples():
        y0 = yy1(r.row_no)
        txt(6, y0, r.genus, 7.1, it=True)
        txt(
            93,
            y0,
            "Yes" if r.exact_match else "No",
            7.3,
            True,
            dark if r.exact_match else muted,
            "center",
        )
        label = (
            r.marked_offsets.replace("-", "−").replace(",", ", ")
            if ca
            else f"+{int(k06.loc[r.row_no, 'offset'])}"
        )
        txt(476, y0, label, 7, ha="center")
        line(113, y0, 445, y0, "#a8b2b6", 0.5)
    for r in ln0.itertuples():
        if max(abs(r.offset_1), abs(r.offset_2)) > radius:
            continue
        x, x1 = xx(r.offset_1), xx(r.offset_2)
        v, v1 = yy1(r.row_1) + 3.7, yy1(r.row_2) - 3.7
        A.add_patch(
            Polygon(
                [(x - 11, v), (x + 11, v), (x1 + 11, v1), (x1 - 11, v1)],
                fc=cmap((r.identity - 0.3) / 0.7),
                ec="none",
                zorder=1,
            )
        )
    for r in q0.itertuples():
        if abs(r.offset) > radius:
            continue
        co = (
            "K00626"
            if not ca and r.offset == k06.loc[r.row_no, "offset"]
            else r.colour_group
        )
        arrow(
            xx(r.offset) - 11.9, yy1(r.row_no), 23.8, r.same_direction, cm[co], 7.2, 4
        )


fig(601)
cl("carboxysome", 9, "a")
panel(4, 175, "b", "Genome phylogeny of 375 MAGs with CsoSCA", 8.55)
panel(249, 175, "c", "Frequency of the −3/+3 arrangement", 8.55)
tree = Phylo.read(p / "CsoSCA_hosts.nwk", "newick")
P = t("S7b_order").set_index("label")
ys = lambda value: 199 + (375 - value) * 0.88
tx = 9
scale = 44
D = tree.depths()
tr = ax(tx, 199, 159, 330)
tr.set(xlim=(0, 159 / scale), ylim=(0.5, 375.5))
tr.axis("off")
assert set(i.name for i in tree.get_terminals()) == set(P.index)


def nt(k):
    x = D[k]
    if k.is_terminal():
        y = P.at[k.name, "y"]
        tr.plot([x, 159 / scale], [y, y], lw=0.14, color="#eceeee")
    else:
        a = [nt(v) for v in k.clades]
        y = (max(a) + min(a)) / 2
        tr.plot([x, x], [min(a), max(a)], lw=0.32, c="#2b3338")
        for u, z in zip(k.clades, a):
            tr.plot([x, D[u]], [z, z], lw=0.32, c="#2b3338")
    return y


assert max(D.values()) <= 159 / scale
for c in tree.get_nonterminals():
    yyx = [P.at[xx.name, "y"] for xx in c.get_terminals()]
    assert max(yyx) - min(yyx) == len(yyx) - 1
nt(tree.root)
pal = {
    "Pseudomonadota": "#008576",
    "Cyanobacteriota": "#3c77bc",
    "Actinomycetota": "#b65382",
    "Unassigned": "#bbb",
    "Vulcanimicrobiota": "#a98b2e",
    "Pair present": "#075996",
    "Pair absent": "#d3d3d3",
    "plus_four": "#f49920",
    "upstream": "#974596",
    "no_other": "#555",
}
for i in range(3):
    txt(188 + 17 * i, 190, str(i + 1), 7.2, True, ha="center")
for r in P.itertuples():
    for i, z in enumerate([r.Phylum, r.Pair, r.Shell]):
        if pd.notna(z):
            box(180 + 17 * i, 199 + (375 - r.y) * 0.88, 16.5, 0.9, pal[z])
line(10, 540, 10 + 0.5 * scale, 540, ink, 1)
txt(39, 540, "0.5 substitutions per site", 7)
txt(247, 193, "Both genes on the CsoSCA strand", 7.5, True)
txt(247, 205, "−3, Rubisco large subunit       +3, shell protein", 7.35)
b = t("block_resampling").query('block_type=="broad"').set_index("phylum")
cc = ax(369, 218, 129, 103)
phy = [
    "Pseudomonadota",
    "Cyanobacteriota",
    "Actinomycetota",
    "Vulcanimicrobiota",
    "Unassigned",
]
for i, z in enumerate(phy):
    r = b.loc[z]
    x = r.fraction * 100
    if r.n >= 20:
        cc.errorbar(
            x,
            4 - i,
            xerr=[[x - 100 * r.q025], [100 * r.q975 - x]],
            fmt="none",
            color=ink,
            lw=0.85,
            capsize=2,
        )
    cc.scatter([x], [4 - i], c="black", s=12)
cc.set(
    yticks=range(4, -1, -1),
    yticklabels=[f"{i}  ({int(b.loc[i, 'hits'])}/{int(b.loc[i, 'n'])})" for i in phy],
    xticks=[0, 25, 50, 75, 100],
    xlim=(-3, 104),
    ylim=(-0.5, 4.5),
)
cc.tick_params(axis="y", length=0)
txt(378, 341, "CsoSCA loci with the −3/+3 arrangement (%)", 7.45, ha="center")
txt(247, 364, "Alternative sets of CsoSCA loci", 8.35, True)
B = t("S7c_host_distribution").set_index(["scope", "phylum"])
dd = ax(363, 381, 135, 110)
for j, g in enumerate(phy[:2]):
    col = [green, orange][j]
    sym = "o" if j == 0 else "^"
    dd.axvline(b.loc[g, "fraction"] * 100, c=col, lw=0.65, ls=(0, (3, 3)))
    for i, s in enumerate(
        ["Without placement reversals", "90/5 representatives", "Full screen, ±3"]
    ):
        r = B.loc[(s, g)]
        dd.scatter(r.fraction * 100, 5 - 2 * i - j, color=col, s=14, marker=sym)
        txt(
            354,
            381 + (2 * i + j + 0.5) * 110 / 6,
            f"{int(r.hits)}/{int(r.loci)}",
            7,
            ha="right",
        )
dd.set(xticks=[0, 25, 50, 75, 100], xlim=(-3, 104), ylim=(-0.5, 5.5), yticks=[])
for i, s in enumerate(["No reversal", "90/5 MAGs", "All scorable"]):
    txt(253, 381 + (2 * i + 1) * 110 / 6, s, 7.2)
txt(380, 511, "CsoSCA loci with the −3/+3 arrangement (%)", 7.45, ha="center")
for j, g in enumerate(phy[:2]):
    A.scatter(
        [277 + j * 116],
        [529 + shift],
        s=14,
        marker=["o", "^"][j],
        color=[green, orange][j],
    )
    txt(284 + j * 116, 529, g, 7.35)
txt(6, 560, "1   Phylum", 7.5, True)
for x, g in zip([67, 156, 241, 317, 399], [phy[0], phy[1], phy[2], phy[3], phy[4]]):
    key(x, 560, pal[g], g, 6.95)
txt(6, 574, "2   −3/+3", 7.5, True)
key(67, 574, pal["Pair present"], "Present")
key(119, 574, pal["Pair absent"], "Absent")
txt(179, 574, "3   Extra shell gene", 7.45, True)
key(263, 574, pal["upstream"], "−4 or −5")
key(324, 574, pal["plus_four"], "+4")
key(364, 574, pal["no_other"], "No extra copy")
shift = 0
save("S6")
fig(139)
cl("metabolism", -6, "b")
save("S7")
W = 233
fig(189)
shift = -17


def gap_label(data, example, limit, below):
    pair = data.loc[data.example == example, ["gap_1_bp", "gap_2_bp"]]
    both = (pair < limit if below else pair > limit).all(axis=1)
    return f"{both.sum()} of {len(pair)} loci"


R = t("Supplementary_Table_6_distances", o)
d = ax(39, 40, 193, 101)
d.set(ylim=(-0.1, 4.98), xlim=(-0.5, 4.5))
d.set_yticks(
    np.log10(1 + np.array([0, 10, 100, 1000, 10000])),
    ["0", "10", "100", "1,000", "10,000"],
)
d.set_ylabel("Median gap to anchor (bp)", fontsize=7.15)
d.set_xticks([])
d.spines[["top", "right"]].set_visible(True)
for i, col in enumerate([blue, "#ede6ce"]):
    A.scatter([42 + 93 * i], [26 + shift], s=21, c=col, ec=ink, lw=0.5)
    txt(49 + 93 * i, 26, ["First flanking gene", "Second flanking gene"][i], 7.0)
for j, i in enumerate([1, 2, 3, 4, 6]):
    v = R[R.example == i]
    r = v.iloc[0]
    m = v[["gap_1_bp", "gap_2_bp"]].median().values
    z = np.log10(1 + m)
    d.plot([j, j], z, color=ink, lw=0.68)
    d.scatter([j, j], z, c=[blue, "#ede6ce"], s=25, ec=ink, lw=0.5, zorder=3)
    x = 39 + (j + 0.62) * 193 / 5
    label = ["Rubisco–shell", "SbtA–PII", "CynR–cyanase", "IVD–AceK", "Phosphate"][j]
    txt(
        x,
        149,
        f"{label}  ({len(v)})\n"
        + (
            f"{int(r.offset_1):+d}/{int(r.offset_2):+d}   "
            + " / ".join(f"{z:g}" for z in m)
            + " bp"
        ).replace("-", "−"),
        6.8,
        rotation=41,
        ha="right",
        rotation_mode="anchor",
        linespacing=1.15,
    )
d.text(2.92, 4.4, "Both gaps <100 bp", ha="center", fontsize=6.75, c="#125280")
d.text(
    2.92,
    3.93,
    gap_label(R, 4, 100, True),
    ha="center",
    fontsize=6.75,
    fontweight="bold",
    c="#154465",
)
d.plot([3, 3], [3.7, 1.88], lw=0.5, color=muted)
d.text(3.75, 2.65, "Both gaps >6 kb", ha="center", fontsize=6.6, c="#125280")
d.text(
    3.75,
    2.18,
    gap_label(R, 6, 6000, False),
    ha="center",
    fontsize=6.65,
    fontweight="bold",
    c="#154465",
)
d.plot([4, 4], [2.98, 3.68], lw=0.45, color=muted)
save("S8")
W = 255
fig(183)
shift = -17
q = t("S9a_checks", o).set_index("example")
d = ax(36, 44, 216, 100)
d.set_yscale("log")
d.set(ylim=(0.072, 145), xlim=(-0.5, 5.5))
d.set_yticks([0.1, 1, 10, 100], ["0.1", "1", "10", "100"])
d.yaxis.set_minor_locator(ticks.NullLocator())
d.set_ylabel("Loci with arrangement (%)", fontsize=7.35)
d.set_xticks([])
d.grid(axis="y", lw=0.45, color="#cdd9df")
d.set_axisbelow(True)
for i, col in enumerate([blue, "#ede6ce"]):
    A.scatter([42 + 91 * i], [28 + shift], s=23, c=col, ec=ink, lw=0.55)
    txt(50 + 91 * i, 28, ["All anchors", "After reference checks"][i], 7.1)
for j in range(6):
    x = 36 + (j + 0.5) * 216 / 6
    txt(x, 154, ["1", "2", "3", "4", "5", "6"][j], 7.35, True, ha="center")
    if j == 5:
        d.scatter(
            [j - 0.06],
            [100 * X.at[6, "anchors_with_pattern"] / counts.at["iota_MICAH", "n_t"]],
            s=24,
            ec=ink,
            lw=0.5,
            c=blue,
        )
        txt(
            x,
            166,
            f"{X.at[6, 'anchors_with_pattern']:,}/{counts.at['iota_MICAH', 'n_t']:,}",
            6.6,
            ha="center",
        )
        txt(x, 177, "n.a.", 7, ha="center")
        continue
    r = q.loc[j + 1]
    m = [
        100 * r.initial_matches / r.initial_anchors,
        100 * r.retained_matches / r.retained_anchors,
    ]
    d.plot([j - 0.1, j + 0.1], m, lw=0.7, c=ink)
    d.scatter(
        [j - 0.1, j + 0.1], m, c=[blue, "#ede6ce"], s=21, ec=ink, lw=0.5, zorder=3
    )
    txt(x, 166, f"{r.initial_matches}/{r.initial_anchors:,}", 6.6, ha="center")
    txt(x, 177, f"{r.retained_matches}/{r.retained_anchors:,}", 6.6, ha="center")
txt(3, 154, "Fig. 4", 6.9, True)
txt(3, 166, "All", 6.85, True)
txt(3, 177, "Retained", 6.85, True)
txt(5, 193, "n.a., no comparable reference check for the PF27546 group.", 7.0, c=muted)
save("S9")
# Supplementary Fig. 10. Draw CDSs in physical coordinates, aligned at the anchor.
W = 510.24
shift = 0
fig(238)
cc = {
    "K02037": "#366866",
    "K02038": "#68a091",
    "K02036": "#16667c",
    "alpha": "#f29453",
    "iota": cyan,
    "other": "#d7dbdd",
}
for x, k, n in zip(
    [14, 109, 202, 327, 364, 442],
    cc,
    [
        "Permease (K02037)",
        "Permease (K02038)",
        "ATP-binding protein (K02036)",
        "α-CA",
        "ι-like (PF27546)",
        "Other ORF",
    ],
):
    key(x, 9, cc[k], n)
txt(14, 28, "Anchor and contig", 7.1, True)
txt(471, 28, "ORF positions", 7.1, True, ha="center")
q = orf.query("panel=='transport'").set_index(["row_no", "offset"])
xx = lambda b: 87 + 348 * (b + 13000) / 27000
yy = lambda row: 49 + 40 * (row - 1)


def edges(row, offset):
    r = q.loc[(row, offset)]
    return xx(r.left_bp), xx(r.right_bp)


cmap = LinearSegmentedColormap.from_list("identity", ["#eff6f8", "#77b3c5"])
for r in ln[
    (ln.panel == "transport") & ln["print"] & (ln.identity >= 0.30)
].itertuples():
    x0, x1 = edges(r.row_1, r.offset_1)
    u0, u1 = edges(r.row_2, r.offset_2)
    y = yy(r.row_1) + 4
    v = yy(r.row_2) - 4
    A.add_patch(
        Polygon(
            [(x0, y), (x1, y), (u1, v), (u0, v)],
            fc=cmap((r.identity - 0.3) / 0.7),
            ec="none",
        )
    )
for r in ch.query("panel=='transport'").itertuples():
    y = yy(r.row_no)
    txt(14, y - 4, r.label, 7.15, True)
    txt(14, y + 6, r.contig, 6.35)
    txt(471, y, r.marked_offsets.replace("-", "−").replace(",", ", "), 7, ha="center")
    line(87, y, 435, y, lw=0.4)
    for offset, gene in q.loc[r.row_no].iterrows():
        x0, x1 = edges(r.row_no, offset)
        arrow(x0, y, x1 - x0, gene.same_direction, cc[gene.colour_group], 8, 3)
line(87, 184, 435, 184)
for k in range(-10, 11, 5):
    x = xx(k * 1000)
    line(x, 184, x, 187)
    txt(x, 193, f"{k:+d}".replace("-", "−") if k else "0", 7.15, ha="center")
txt(261, 205, "Distance from the midpoint of the anchor gene (kb)", 7.5, ha="center")
txt(180, 226, "Amino acid identity (%)     30", 7)
for j in range(64):
    box(276 + j * 0.7, 223, 0.73, 6, cmap(j / 63))
txt(325, 226, "100", 7)
save("S10")
# Supplementary Fig. 11. Use the same records as the sensitivity analyses.
fig(563)
for j, title in enumerate(
    [
        "Loci observable at each window size",
        "Complete ±10 windows by assembly quality",
        "Visibility of the −3/+3 pair at CsoSCA loci",
        "Extent of recurrent arrangements",
        "Additional enrichments in shorter windows",
        "Control availability and enrichment",
    ]
):
    panel(12 + 247 * (j % 2), [10, 190, 357][j // 2], "abcdef"[j], title, 8.4)
q = t("S10a_observability")
a = ax(43, 50, 194, 95)
for name, colour, kind in [
    ("All loci", blue, "catalogue"),
    ("Representatives", orange, "representative"),
]:
    total = q[kind + "_loci"]
    y = 100 * q["observable_" + kind] / total
    a.plot(
        q.radius,
        y,
        "o-",
        color=colour,
        lw=1.2,
        ms=3,
        label=f"{name} ({total.iloc[0]:,})",
    )
a.legend(
    loc="lower center",
    bbox_to_anchor=(0.5, 1),
    frameon=False,
    ncol=2,
    fontsize=6.6,
    handlelength=1,
)
a.set(
    xticks=q.radius,
    ylim=(0, 100),
    yticks=range(0, 101, 25),
    xlabel="ORFs on each side of the anchor",
    ylabel="Observable loci (%)",
)
for i in [4, 9]:
    a.annotate(
        f"{y.iloc[i]:.1f}%",
        (q.radius.iloc[i], y.iloc[i]),
        xytext=(-5, 7),
        textcoords="offset points",
        ha="center",
        fontsize=7,
    )
v = t("assembly_quality").query("scope=='All'")
x = "N50_kb"
y = "completeness_percent"
grid = v.pivot(index=y, columns=x, values="full_percent").loc[
    v[y].unique()[::-1], v[x].unique()
]
a = ax(273, 50, 116, 60)
im = a.imshow(grid, aspect="auto", vmin=0, vmax=100, cmap="Blues")


def sizes(k, L):
    return [f"{z}  ({v.loc[v[k] == z, 'loci'].sum():,})" for z in L]


a.set_xticks(
    range(len(grid.columns)),
    sizes(x, grid.columns),
    fontsize=6.65,
    rotation=40,
    ha="right",
)
a.set_yticks(range(len(grid)), sizes(y, grid.index), fontsize=6.65)
a.yaxis.tick_right()
a.tick_params(length=0)
for i, row in enumerate(grid.values):
    for j, z in enumerate(row):
        a.text(
            j,
            i,
            f"{z:.1f}",
            ha="center",
            va="center",
            color="white" if z > 55 else ink,
            fontsize=6.85,
        )
f.colorbar(im, cax=ax(464, 48, 6, 108), ticks=[0, 25, 50, 75, 100])
txt(380, 26, "Columns, contig N50 (kb)     Rows, completeness (%)", 7.1, ha="center")
txt(379, 169, "Loci with complete windows (%)", 7.3, ha="center")


def stacks(a, q, palette):
    base = np.zeros(len(q))
    for name, c in zip(q.columns, palette):
        a.bar(range(len(q)), q[name], bottom=base, color=c, label=name, width=0.7)
        if len(q) == 3:
            for j, z in enumerate(q[name]):
                if z:
                    a.text(
                        j,
                        base[j] + z / 2,
                        str(z),
                        color="white" if c == blue else ink,
                        ha="center",
                        va="center",
                    )
        base += q[name].values
    for j, v in enumerate(base):
        a.text(j, v + 30, f"{v:,.0f}", ha="center", fontsize=6.45)
    a.set_xticks(range(len(q)), q.index)
    a.set_ylim(0, max(base) * 1.22)
    a.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, 1.06 if len(q) == 3 else 1.20),
        frameon=False,
        ncol=len(q.columns),
        fontsize=6.6,
        handlelength=1,
    )


a = ax(53, 224, 182, 85)
v = t("S10c_visibility").set_index("shorter_flank_ORFs")
stacks(a, v, [blue, "#eace91", grey])
a.set(ylabel="CsoSCA loci", xlabel="ORFs available on both sides")
a = ax(293, 231, 202, 78)
v = t("S10d_minimum_radius").set_index("radius")
stacks(a, v, [blue, "#eace91"])
a.set(ylabel="Arrangements", xlabel="Minimum radius (ORFs)")
l = v.loc[:5].sum().sum()
total = v.sum().sum()
txt(
    393,
    220,
    f"Within ±5    {l:,} ({100 * l / total:.1f}%)    Beyond ±5    {total - l:,} ({100 * (1 - l / total):.1f}%)",
    7,
    ha="center",
)
q = t("S10e_BY").query("group=='All'").set_index("radius")
a = ax(47, 401, 192, 119)
a.bar(q.index, q.only_narrower, color=[orange if i == 5 else blue for i in q.index])
a.set(
    xticks=q.index,
    xlabel="ORFs on each side of the anchor",
    ylabel="Additional enriched arrangements",
    ylim=(0, q.only_narrower.max() * 1.2),
)
a.yaxis.set_major_formatter("{x:,.0f}")
a.text(5, q.at[5, "only_narrower"] + 40, f"+{q.at[5, 'only_narrower']:,}", ha="center")
assert q.at[5, "retained_primary"] == q.at[5, "intersection"]
txt(
    143,
    382,
    f"At ±5 ORFs, all {q.at[5, 'intersection']:,} eligible hits remained significant",
    7.1,
    ha="center",
)
a = ax(288, 393, 192, 77)
r = (
    t("S10f_control_resampling")
    .query("k==5")
    .set_index("arm")
    .loc[["original_conditions", "nonoverlap", "tol10", "tol30", "GC", "same_only"]]
)
positions = np.arange(len(r))
for j, (numbers, base, col, label) in enumerate(
    [
        (r.p0_target_min, counts.n_t.sum(), blue, "Anchors retained"),
        (r.by_positive_all, counts.by05.sum(), orange, "Positive in 30 draws"),
    ]
):
    v = 100 * numbers / base
    a.bar(positions + (j - 0.5) * 0.37, v, width=0.35, label=label, color=col)
    if not j:
        a.text(
            positions[-1] - 0.18,
            v.iloc[-1] + 4,
            f"{v.iloc[-1]:.1f}",
            fontsize=6.5,
            ha="center",
        )
a.set(ylim=(0, 105), yticks=range(0, 101, 25), ylabel="Anchors or arrangements (%)")
a.set_xticks(
    positions,
    [
        "Standard",
        "Non-overlap",
        "10% tolerance",
        "30% tolerance",
        "Composition",
        "Same contig",
    ],
    rotation=35,
    ha="right",
)
a.legend(
    loc="lower center", bbox_to_anchor=(0.5, 1), frameon=False, ncol=2, fontsize=6.9
)
save("S11")
