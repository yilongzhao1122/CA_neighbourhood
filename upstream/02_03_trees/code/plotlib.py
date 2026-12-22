"""Draw all panels directly from the tabulations and the original tree topologies."""

from pathlib import Path
from collections import defaultdict
from math import sin, cos, pi
import numpy as np
import pandas as pd
import matplotlib as mpl

mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle, Wedge, Circle, Polygon
from matplotlib.lines import Line2D
from Bio import Phylo
import sys

try:
    from audit_panel_alignment import require_matplotlib_panel_alignment
except ImportError:
    require_matplotlib_panel_alignment = None

root = Path(__file__).resolve().parents[1]
out = root / "figures"
qa = root / "qa"
for d in (out, qa):
    d.mkdir(exist_ok=True)
mpl.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Liberation Sans", "Arial", "DejaVu Sans"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "font.size": 7,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.linewidth": 0.65,
        "legend.frameon": False,
        "text.color": "#18222c",
        "savefig.facecolor": "white",
        "svg.hashsalt": "ca-loci",
    }
)


def read(name):
    return pd.read_csv(
        next((root / "protein/data").glob(name + "*.tsv")), sep="\t", low_memory=False
    )


edges = read("Edges")
terms = read("Table_S7_")
sums = read("Table_S6_").set_index("tree")
refs = read("References")
trees = [
    "alpha_HHQ",
    "beta",
    "CsoSCA",
    "gamma",
    "delta",
    "zeta",
    "theta",
    "iota_MICAH",
    "iota_LCIP",
]
titles = [
    "α-CA and α-like HHQ",
    "β-CA (PF00484)",
    "β-CA (CsoSCA)",
    "γ-CA",
    "δ-like",
    "ζ-like",
    "θ/LCIB-like",
    "ι-like (PF27546)",
    "ι-like (LCIP63)",
]
tn = dict(zip(trees, titles))
ink = "#18222c"
grey = "#53616e"
pale = "#e9edf1"
teal = "#147c83"
ochre = "#d48233"
navy = "#234b80"
slate = "#96a2ad"
hues = ["#b9c4ce", "#7ac8be", "#189c9a", "#2770ae", "#5c388c", "#bc315a"]
cuts = np.array([1, 2, 10, 100, 1000])


def canvas(heights, gaps):
    height = sum(heights) + sum(gaps) + 4
    fig = plt.figure(figsize=(183 / 25.4, height / 25.4), dpi=300)
    axs = []
    yy = 2.0
    for i, h in enumerate(heights):
        for x in (2, 93.5):
            code = chr(97 + len(axs))
            ax = fig.add_axes(
                [x / 183, 1 - (yy + h) / height, 87.5 / 183, h / height], label=code
            )
            ax.set_xlim(0, 87.5)
            ax.set_ylim(h, 0)
            ax.axis("off")
            ax.text(0.4, 2.05, code, weight="bold", size=9, ha="left", va="center")
            axs.append(ax)
        yy += h + (gaps[i] if i < len(gaps) else 0)
    fig.hh = height
    return fig, axs


def save(fig, name):
    fig.canvas.draw()
    lett = [a.get_label() for a in fig.axes]
    if require_matplotlib_panel_alignment:
        if name == "Figure_3":
            rows = [lett[i : i + 3] for i in [0, 3, 6]]
            columns = [lett[i::3] for i in range(3)]
        elif name == "Figure_2":
            rows = [["a", "b"]]
            columns = []
        elif name in ("Figure_S2", "Figure_S3"):
            rows = [["b", "c"]]
            columns = [["a", "d"]]
        elif name == "Figure_S8":
            rows = [["b", "c"], ["d", "e"]]
            columns = [["b", "d"], ["c", "e"]]
        else:
            rows = [lett[k : k + 2] for k in range(0, len(lett), 2)]
            columns = [lett[j::2] for j in range(2)] if len(lett) > 2 else []
        special = (
            [
                dict(
                    panels=["a", "b"],
                    checks=["panel-width"],
                    reason="The first panel is a five-column count table. The second contains eight source and domain columns. The third spans both tables.",
                )
            ]
            if name == "Figure_2"
            else []
        )
        require_matplotlib_panel_alignment(
            fig,
            json_out=qa / (name + ".alignment.json"),
            row_groups=rows,
            column_groups=columns,
            exemptions=special,
            require_panel_labels=True,
            strict=True,
        )
    for t in fig.findobj(mpl.text.Text):
        if t.get_visible() and t.get_text() and not t.get_in_layout() == False:
            a = t.get_window_extent().transformed(fig.transFigure.inverted())
            if a.xmin < -0.001 or a.xmax > 1.001 or a.ymin < -0.001 or a.ymax > 1.001:
                print("Margin check", name, t.get_text(), a)
    fig.savefig(out / (name + ".pdf"))
    fig.savefig(out / (name + ".svg"))
    fig.savefig(out / (name + ".png"), dpi=400)
    fig.savefig(out / (name + ".tiff"), dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)


def text(a, x, y, s, sz=6.6, ha="left", bold=False, c=ink, **kwargs):
    return a.text(
        x,
        y,
        s,
        va="center",
        ha=ha,
        fontsize=sz,
        color=c,
        fontweight="bold" if bold else "normal",
        **kwargs,
    )


def head(a, s):
    text(a, 5.5, 2.05, s, 7.5, bold=True)


def box(a, x, y, w, h, c):
    a.add_patch(Rectangle((x, y), w, h, fc=c, ec="none"))


def rule(a, x1, y1, x2, y2, c=slate, w=0.5):
    a.plot([x1, x2], [y1, y2], color=c, lw=w, solid_capstyle="butt", clip_on=False)


def dot(a, x, y, r, c):
    a.add_patch(Circle((x, y), r, fc=c, ec="none", zorder=6))


def point(fig, x, y, s, sz=6.45, bold=False, ha="left", c=ink):
    fig.text(
        x / 183,
        1 - y / fig.hh,
        s,
        fontsize=sz,
        weight="bold" if bold else "normal",
        ha=ha,
        va="center",
        color=c,
    )


def swatch(fig, x, y, w, h, c):
    fig.add_artist(
        Rectangle(
            (x / 183, 1 - (y + h / 2) / fig.hh),
            w / 183,
            h / fig.hh,
            fc=c,
            ec="none",
            transform=fig.transFigure,
        )
    )


def orientation(path):
    # Display from a centroid without changing any unrooted bipartition.
    tr = Phylo.read(path, "newick")
    adj = defaultdict(list)
    for node in tr.find_clades():
        for child in node:
            adj[node].append(child)
            adj[child].append(node)
    leaves = frozenset(n.name for n in tr.get_terminals())
    from functools import lru_cache

    @lru_cache(None)
    def below(node, prev):
        if len(adj[node]) == 1:
            return frozenset([node.name])
        return frozenset().union(
            *(below(ch, node) for ch in adj[node] if ch is not prev)
        )

    cent = min(
        tr.get_nonterminals(), key=lambda n: max(len(below(ch, n)) for ch in adj[n])
    )
    children = {}
    seq = []
    indices = {}

    def track(n, parent):
        kids = sorted(
            [c for c in adj[n] if c is not parent],
            key=lambda c: (len(below(c, n)), min(below(c, n))),
        )
        children[n] = kids
        if not kids:
            indices[n] = len(seq)
            seq.append(n.name)
        else:
            for child in kids:
                track(child, n)
            indices[n] = np.mean([indices[kids[0]], indices[kids[-1]]])

    track(cent, None)
    return cent, children, seq, indices, below, leaves


landmarks = {
    "R_CAref_CAS2": "CAS2",
    "R_CAref_CcaA": "CcaA",
    "R_CamH": "CamH",
    "R_CAD": "6SC4",
    "R_HTA426": "HTA426",
    "R_UNP_P40881": "Cam",
}


def radial(a, family, masked=False):
    path = (
        root
        / "protein/trees"
        / ("alpha_three_positions_masked.nwk" if masked else family + "_core50.nwk")
    )
    rt, kids, seq, indices, below, alltips = orientation(path)
    n = len(seq)
    x0 = 43.7
    y0 = 46.3
    gap = 2 * pi / n
    if masked:
        type_map = read("Masked_tips").set_index("leaf").type.to_dict()
        colors = {
            "alpha": navy,
            "eta": "#ce3f5f",
            "uncertain": "#aeb2b9",
            "HHQ": "#d78928",
            "HHH": "#59b1ab",
        }
        head(a, "Phylogeny with three aligned positions masked")
    else:
        E = edges[edges.tree == family]
        values = {frozenset(v.tips.split(",")): v.occurrences for v in E.itertuples()}
        assert sum(values.values()) >= sums.loc[family, "loci"]
        H = terms[terms.tree == family]
        head(a, tn[family])
        text(
            a,
            87.1,
            2.05,
            f"{int(sums.loc[family, 'loci']):,} loci",
            6.8,
            "right",
            c=grey,
        )

    # Rotation only changes the drawing. Use open sectors to fit landmark labels.
    def angle(i):
        return rotation - i * gap

    rotation = pi / 2
    if family in ("beta", "gamma"):
        index = [i for i, l in enumerate(seq) if l in landmarks]
        rotation = min(
            np.linspace(0, 2 * pi, 360),
            key=lambda u: sum(
                max(0, abs(cos(u - i * gap)) - 0.85) ** 2
                + max(0, abs(sin(u - i * gap)) - 0.94) ** 2
                for i in index
            ),
        )
    R = 33.4 if family in ("beta", "gamma") else 36.2

    def pos(radius, angle):
        return x0 + radius * cos(angle), y0 - radius * sin(angle)

    def sector(r1, r2, i, j, color):
        a.add_patch(
            Wedge(
                (x0, y0),
                r2,
                -np.degrees(angle(i)),
                -np.degrees(angle(j)),
                width=r2 - r1,
                fc=color,
                lw=0,
                zorder=0,
            )
        )

    if not masked:
        sector(R + 2.05, R + 3.75, -0.5, n - 0.5, pale)
        for row in H.itertuples():
            ids = sorted(seq.index(t) for t in row.tips.split(","))
            assert ids[-1] - ids[0] + 1 == len(ids)
            a0 = ids[0] - 0.38
            b0 = ids[-1] + 0.38
            sector(
                max(
                    R * 0.40,
                    R * (1 - (len(ids) / n) ** 0.35) / (1 - (1 / n) ** 0.35) - 1,
                ),
                R + 1.55,
                a0,
                b0,
                "#d9f0ee" if row.recurrent else "#fce6ce",
            )
            sector(R + 2.05, R + 3.75, a0, b0, teal if row.recurrent else ochre)
    else:
        for i, leaf in enumerate(seq):
            sector(R + 0.5, R + 3.4, i - 0.47, i + 0.47, colors[type_map[leaf]])
    observed = set()

    def branch(node, parent, radius):
        if not kids[node]:
            return
        angles = [angle(indices[x]) for x in kids[node]]
        if node is rt:
            radius = 1.15
            angles_big = np.linspace(angles[-1], angles[0], 120)
        else:
            angles_big = np.linspace(angles[-1], angles[0], 40)
        a.plot(
            x0 + radius * np.cos(angles_big),
            y0 - radius * np.sin(angles_big),
            lw=0.51,
            color="#87939f",
            solid_capstyle="round",
        )
        for child, theta in zip(kids[node], angles):
            bset = below(child, node)
            r2 = R * (1 - (len(bset) / n) ** 0.35) / (1 - (1 / n) ** 0.35)
            key = min((bset, alltips - bset), key=lambda x: (len(x), sorted(x)))
            observed.add(key)
            if masked:
                color = colors[type_map[child.name]] if len(bset) == 1 else "#687b8b"
                width = 0.68 if len(bset) == 1 else 0.5
            else:
                level = int(np.searchsorted(cuts, values[key], side="right"))
                color = hues[level]
                width = [0.53, 0.68, 0.89, 1.09, 1.35, 1.6][level]
            rule(a, *pos(radius, theta), *pos(r2, theta), color, width)
            branch(child, node, r2)

    branch(rt, None, 0)
    assert masked or observed == set(values)
    if not masked:
        for i, l in enumerate(seq):
            th = angle(i)
            if l.startswith("R_"):
                px, py = pos(R + 1, th)
                a.scatter(
                    [px], [py], s=8, marker="D", c=ink, edgecolors="none", zorder=6
                )
            else:
                dot(a, *pos(R + 1, th), 0.27, "#999faa")
            if l in landmarks:
                tx, ty = pos(R + (8.35 if l == "R_CAref_CAS2" else 5.35), th)
                ha = (
                    "center"
                    if abs(cos(th)) < 0.33
                    else ("left" if cos(th) > 0 else "right")
                )
                text(a, tx, ty, landmarks[l], 6.4, ha, True)
    else:
        for i, (name, k) in enumerate(
            [
                ("HHQ", "HHQ"),
                ("HHH", "HHH"),
                ("α reference", "alpha"),
                ("η reference", "eta"),
                ("Uncertain", "uncertain"),
            ]
        ):
            x = [1, 13.5, 26, 46, 66][i]
            box(a, x, 88.6, 2.7, 1.9, colors[k])
            text(a, x + 3.5, 89.55, name, 6.25)


def control_panel(a):
    head(a, "Reference proteins retained at each step")
    r = read("Reference_counts").set_index(["lane", "endpoint"])
    for j, t in enumerate(
        ["Aligned\nresidues", "CA reference\nmatch", "Score\nmargin"]
    ):
        text(a, 44.5 + 16.8 * j, 8.5, t, 6.55, "center", True, linespacing=1.02)
    for i, (key, label) in enumerate(
        [
            (("beta", "pos"), "β-CA references"),
            (("beta", "rival"), "β-CA-like hydrolases"),
            (("gamma", "pos"), "γ-CA references"),
            (("gamma", "nd"), "γ, low or undetected activity"),
        ]
    ):
        row = r.loc[key]
        y = 15.8 + i * 6.3
        text(a, 0.7, y, label, 6.5)
        for j, k in enumerate(["sites", "match", "combined"]):
            v = row[k] / row.n
            x = 44.5 + 16.8 * j
            box(
                a,
                x - 8.1,
                y - 2.87,
                16.2,
                5.74,
                mpl.colormaps["Blues"](0.04 + 0.85 * v),
            )
            text(
                a,
                x,
                y,
                f"{row[k]}/{row.n}",
                6.8,
                "center",
                False,
                "white" if v > 0.63 else ink,
            )


def drops(a):
    head(a, "γ-CA loci retained after each reference group removal")
    r = read("Gamma_dropouts").set_index("removed")
    names = [
        ("CamH", "Cam and CamH"),
        ("CaCA", "CaCA"),
        ("CrCA", "CrCA"),
        ("BP-1", "BP-1"),
        ("CAD", "6SC4"),
        ("Glp1_AY463240_full312", "Glp1"),
        ("PhaCA", "PhaCA"),
        ("UNP_I1KHY6", "I1KHY6"),
    ]
    x0 = 24.0
    w = 51.5
    for i, (k, lab) in enumerate(names):
        y = 7.45 + 3.82 * i
        text(a, 0.6, y, lab, 6.45)
        val = int(r.loc[k, "joint"])
        box(a, x0, y - 1.08, w, 2.16, pale)
        box(a, x0, y - 1.08, w * val / 3436, 2.16, navy)
        text(a, 86.7, y, f"{val:,}", 6.5, "right")
    for v in [0, 50, 100]:
        text(a, x0 + w * v / 100, 38.35, str(v) + "%", 6.25, "center", c=grey)


def group_bars(a):
    head(a, "Loci assigned to a terminal group")
    x0 = 30
    w = 40
    for v in [0, 25, 50, 75, 100]:
        text(a, x0 + w * v / 100, 7.1, str(v) + "%", 6.1, "center", c=grey)
    text(a, 87, 7.1, "Assigned", 6.3, "right", True)
    for i, k in enumerate(trees):
        r = sums.loc[k]
        y = 11.35 + 4.4 * i
        text(a, 0.6, y, tn[k], 6.45)
        box(a, x0, y - 1.29, w, 2.58, pale)
        box(a, x0, y - 1.29, w * r.assigned / r.loci, 2.58, ochre)
        box(a, x0, y - 1.29, w * r.recurrent_split / r.loci, 2.58, teal)
        text(a, 87, y, f"{int(r.assigned):,}", 6.5, "right")


def ref_groups(a):
    head(a, "Reference tests within terminal groups")
    for x, s in [
        (1, "Reference"),
        (34.5, "Trees"),
        (55, "Loci passing"),
        (86.8, "Passed / total"),
    ]:
        text(
            a,
            x,
            7.4,
            s,
            6.25,
            ("left" if x == 1 else "right" if x > 80 else "center"),
            True,
        )
    rows = [
        ("CcaA", "β   CcaA"),
        ("CAS2", "β   CAS2"),
        ("CamH", "γ   CamH"),
        ("CAD", "γ   6SC4"),
        ("HTA426,gamma_apCA", "γ   HTA426, γ-apCA"),
        ("UNP_P40881", "γ   Cam"),
    ]
    for i, (key, label) in enumerate(rows):
        r = terms[terms.reference_names.eq(key)].iloc[0]
        y = 12.1 + i * 5.45
        text(a, 0.7, y, label, 6.4)
        for j, k in enumerate(["newseed", "occup80", "allcolumns", "altmodel"]):
            box(
                a,
                28.65 + 3.02 * j,
                y - 1.25,
                2.42,
                2.5,
                teal if r[k + "_supported"] else ochre,
            )
        box(a, 43.5, y - 1.25, 21.8, 2.5, pale)
        box(a, 43.5, y - 1.25, 21.8 * r.passed / r.loci, 2.5, navy)
        text(a, 86.8, y, f"{int(r.passed):,} / {r.loci:,}", 6.35, "right")
    text(a, 0.7, 46.65, "Trees, left to right", 6.25, bold=True)
    text(a, 23.4, 46.65, "seed, 80% occupancy, all columns, model", 6.25, c=grey)


def masked():
    fig, (a, b, c, d) = canvas([92, 78], [6.5])
    radial(a, "mask", True)
    head(b, "Distance to the nearest reference")
    vals = read("Table_S12_")
    x0 = 12.5
    y0 = 76.0
    w = 63.0
    vmax = 6
    rule(b, x0, y0, x0 + w, y0, ink)
    rule(b, x0, y0, x0, y0 - w, ink)
    for k in range(7):
        x = x0 + w * k / vmax
        y = y0 - w * k / vmax
        rule(b, x, y0, x, y0 + 1, ink)
        rule(b, x0 - 1, y, x0, y, ink)
        text(b, x, y0 + 3.15, str(k), 6.35, "center")
        text(b, x0 - 2.5, y, str(k), 6.35, "right")
    text(
        b, x0 + w / 2, 85, "Nearest α reference (substitutions per site)", 6.8, "center"
    )
    text(
        b,
        2.7,
        y0 - w / 2,
        "Nearest η reference (substitutions per site)",
        6.8,
        "center",
        rotation=90,
        rotation_mode="anchor",
    )
    assert vals.eta_distance.max() <= vmax
    b.plot([x0, x0 + w], [y0, y0 - w], color=slate, lw=0.75, dashes=(3, 2))
    b.scatter(
        x0 + w * vals.alpha_distance / vmax,
        y0 - w * vals.eta_distance / vmax,
        s=13,
        c="#177d89",
        alpha=0.65,
        edgecolors="white",
        linewidths=0.26,
        zorder=4,
    )
    text(b, 14.5, 16.8, "Closer to α", 6.6, c=teal, bold=True)
    text(b, 73, 72, "Closer to η", 6.6, "right", c="#be3c59", bold=True)
    import core as co

    pairs = co.rd("S12_Cam_pairs")
    head(c, "Sequence identity of paired γ-CA domains to Cam and CamH")
    u = pairs.drop_duplicates(["leaf_Cam", "leaf_CamH"])
    X = lambda val: 14 + 55.5 * (val - 25) / 60
    Y = lambda val: 65 - 55.5 * (val - 25) / 60
    for v in [30, 40, 50, 60, 70, 80]:
        text(c, X(v), 68, str(v), 6.35, "center")
        text(c, 12, Y(v), str(v), 6.35, "right")
        rule(c, X(v), 65, X(v), 66, ink)
        rule(c, 13, Y(v), 14, Y(v), ink)
    rule(c, 14, 65, 69.5, 65, ink)
    rule(c, 14, 9.5, 14, 65, ink)
    c.plot([14, 69.5], [65, 9.5], color=slate, lw=0.7, dashes=(3, 2))
    text(c, 42, 73, "Identity to Cam (%)", 6.8, "center")
    text(
        c,
        3.4,
        37.3,
        "Identity to CamH (%)",
        6.8,
        "center",
        rotation=90,
        rotation_mode="anchor",
    )
    for k, color, marker in [("first", navy, "o"), ("second", ochre, "s")]:
        c.scatter(
            X(u[k + "_to_Cam"]),
            Y(u[k + "_to_CamH"]),
            s=15,
            c=color,
            marker=marker,
            alpha=0.75,
            edgecolors="white",
            linewidths=0.3,
            zorder=5,
        )
    text(c, 30, 17.7, "CamH group", 6.65, bold=True, c="#a2571b")
    text(c, 48, 50, "Cam group", 6.65, bold=True, c=navy)
    head(d, "MAGs with loci in the Cam and CamH groups")
    x0 = 12
    y0 = 65.0
    w = 67.0
    h = 52.0

    def tx(x):
        return x0 + w * (x - 0.7) / 0.29

    def ty(y):
        return y0 - y / 20 * h

    for val in range(0, 21, 5):
        y = ty(val)
        rule(d, x0, y, x0 + w, y, "#dee3e8", 0.45)
        text(d, x0 - 1.7, y, str(val), 6.25, "right")
    text(
        d,
        2.45,
        39,
        "MAGs or distinct pairs",
        6.8,
        "center",
        rotation=90,
        rotation_mode="anchor",
    )
    vs = [0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 0.99]
    res = []
    for v in vs:
        text(d, tx(v), 68.3, f"{v:.2f}", 6.35, "center")
        sel = pairs[(pairs.weight1 >= v) & (pairs.weight2 >= v)]
        res.append([v, len(sel), len(sel.drop_duplicates(["leaf_Cam", "leaf_CamH"]))])
    t = pd.DataFrame(res, columns=["threshold", "genomes", "pairs"])
    co.save(t, "S12_pair_thresholds.tsv")
    for k, col, mark in [("genomes", navy, "o"), ("pairs", teal, "s")]:
        d.plot(
            tx(t.threshold),
            ty(t[k]),
            color=col,
            lw=1.2,
            marker=mark,
            ms=4,
            markeredgecolor="white",
            markeredgewidth=0.32,
        )
    text(d, 46, 73.5, "Minimum summed likelihood weight ratio", 6.8, "center")
    dot(d, 13, 8.1, 0.75, navy)
    text(d, 15, 8.15, "MAGs", 6.5)
    box(d, 31, 7.4, 1.55, 1.55, teal)
    text(d, 34, 8.15, "Distinct domain pairs", 6.55)
    save(fig, "Figure_S7")


def threshold(a):
    head(a, "Effect of the placement weight threshold")
    t = read("Weight_thresholds").query('tree=="all"')
    x0 = 14.5
    y0 = 68.0
    w = 68.0
    h = 51.0

    def tx(x):
        return x0 + w * (x - 0.7) / 0.29

    def ty(y):
        return y0 - y / 20000 * h

    for val in range(0, 20001, 5000):
        y = ty(val)
        rule(a, x0, y, x0 + w, y, "#dee3e8", 0.45)
        text(a, x0 - 1.7, y, f"{val:,}", 6.25, "right")
    text(
        a, 1.1, 42, "Candidate loci", 6.8, "center", rotation=90, rotation_mode="anchor"
    )
    for v in t.threshold:
        text(a, tx(v), 72.1, f"{v:.2f}", 6.4, "center")
    for c, clr, mark in [("assigned", navy, "o"), ("recurrent_split", teal, "s")]:
        a.plot(
            tx(t.threshold),
            ty(t[c]),
            color=clr,
            lw=1.25,
            marker=mark,
            ms=3.65,
            markeredgecolor="white",
            markeredgewidth=0.4,
        )
    text(a, 48.5, 78.4, "Minimum summed likelihood weight ratio", 6.8, "center")
    dot(a, 15, 9.9, 0.73, navy)
    text(a, 17, 9.9, "All terminal groups", 6.35)
    box(a, 40.9, 9.15, 1.5, 1.5, teal)
    text(a, 43.8, 9.9, "Supported in all four trees", 6.35)
