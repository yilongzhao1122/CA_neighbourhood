"""Final-size drawing coordinates in pt, with top-left origin. Original data never jittered horizontally."""

from pathlib import Path
import os
import numpy as np
import pandas as pd

os.chdir(Path(__file__).resolve().parent)
for name in ("figures", "qa"):
    Path(name).mkdir(exist_ok=True)


def read(name):
    return pd.read_table("input/" + name + ".tsv", keep_default_na=False)


order = ["CsoS2", "AceK", "CynS", "SbtA", "NarI"]
names = [
    "α-Carboxysome",
    "IVD-like / AceK-like",
    "Cyanase-like",
    "SbtA-like / PII-like",
    "Nitrate reduction",
]
states = ["local", "same_replicon_distal", "other_replicon_only", "undetected"]

import matplotlib as mpl

mpl.use("Agg")
from matplotlib import pyplot as plt, transforms, font_manager
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.path import Path as MPath
from matplotlib.textpath import TextToPath
from pygenomeviz.patches import Arrow
import json, math

font = next(
    (
        ft
        for ft in ("Arial", "Helvetica", "Liberation Sans")
        if ft in {k.name for k in font_manager.fontManager.ttflist}
    ),
    "Liberation Sans",
)
mpl.rcParams.update(
    {
        "savefig.bbox": None,
        "savefig.pad_inches": 0,
        "font.family": font,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "svg.hashsalt": "CA-5",
        "axes.unicode_minus": True,
        "path.simplify": False,
        "pdf.compression": 8,
    }
)
W = 183 * 72 / 25.4
ink = "#18242E"
gray = "#405363"
rule = "#CAD5DC"
light = "#E6EBEF"
blue = "#277CB2"
navy = "#075896"
pale = "#A7D5EA"
gold = "#F39A25"
other = "#DFE4E8"
red = "#A02551"
green = "#008576"
teal = "#009DC3"
statescol = [blue, pale, gold, other]
palette = {
    "Other": "white",
    "CbbL": "#114779",
    "CbbS": "#6091BF",
    "CsoS2": green,
    "CsoSCA": teal,
    "BMCP": "#F1A537",
    "BMCHT": "#DB7431",
    "CbbQ": "#829763",
    "Pseudo": "white",
    "Alpha": red,
    "CynS": "#695B87",
    "CynR": "#ADBC69",
}


def source(name):
    return pd.read_table("source_data/" + name + ".tsv", keep_default_na=False)


def begin(height):
    global fig, ax, H, boxes
    H = height
    boxes = {}
    fig = plt.figure(figsize=(W / 72, H / 72))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set(xlim=(0, W), ylim=(H, 0))
    ax.axis("off")


def T(x, y, s, sz=6.5, c=ink, b=False, ha="left", it=False, **kw):
    return ax.text(
        x,
        y,
        str(s),
        fontsize=sz,
        color=c,
        fontweight="bold" if b else "normal",
        fontstyle="italic" if it else "normal",
        ha=ha,
        va="center",
        zorder=9,
        **kw,
    )


def mid(x, y, s, *args, **kw):
    return T(x, y, s, *args, ha="center", **kw)


def end(x, y, s, *args, **kw):
    return T(x, y, s, *args, ha="right", **kw)


def line(x, y, xx, yy, c=rule, w=0.4, ls="-", z=1):
    ax.plot([x, xx], [y, yy], lw=w, color=c, solid_capstyle="butt", ls=ls, zorder=z)


def box(x, y, w, h, c, edge="none", lw=0.3, z=2, ls="-"):
    ax.add_patch(Rectangle((x, y), w, h, lw=lw, fc=c, ec=edge, zorder=z, ls=ls))


def point(x, y, marker, sz, c, ec="none", lw=0.5, z=6):
    ax.plot([x], [y], marker=marker, ms=sz, mfc=c, mec=ec, mew=lw, lw=0, zorder=z)


def legend(x, y, col, label, sz=6.25):
    box(x, y - 2.4, 4.8, 4.8, col, "#53606B" if col == "white" else "none", 0.4)
    T(x + 7, y, label, sz)


def panel(k, x, y, s, right, bot):
    boxes[k] = (x, y - 5, right, bot, T(x, y, k, 8.7, ink, True))
    T(x + 10, y, s, 7.55, ink, True)


def axis(y, fn, ticks, labels=None, size=6.0, base=None):
    a, b = base or (fn(ticks[0]), fn(ticks[-1]))
    line(a, y, b, y, gray, 0.5)
    for v, l in zip(ticks, labels if labels else ticks):
        x = fn(v)
        line(x, y, x, y + 2.4, gray, 0.45)
        mid(x, y + 7, str(l), size, gray)


def arrow(x, y, w, h, forward, kind):
    ec = (
        red
        if kind in ["Pseudo", "Alpha"]
        else ("#54595D" if kind == "Other" else "#354859")
    )
    lw = 0.8 if kind in ["Pseudo", "Alpha"] else (0.44 if kind == "Other" else 0.29)
    obj = Arrow(
        0,
        w,
        1 if forward else -1,
        max_size=min(h * 0.49, w * 0.54) / 0.015,
        bigstyle=True,
        shaft_ratio=0.78,
        ylim=(-h / 2, h / 2),
        fc=palette[kind],
        ec=ec,
        lw=lw,
        joinstyle="round",
        ls=(0, (1.55, 0.85)) if kind == "Pseudo" else "-",
        zorder=6,
    )
    obj.set_transform(transforms.Affine2D().translate(x, y) + ax.transData)
    ax.add_patch(obj)


def save(name):
    fig.canvas.draw()
    report = {
        "schema_version": 1,
        "figure": {"width_pt": W, "height_pt": H},
        "panels": [],
        "row_groups": [["a", "b"], ["c", "d"]] if len(boxes) > 1 else [],
        "column_groups": [],
    }
    for k, (x, y, r, bot, lab) in boxes.items():
        anchor = lab.get_transform().transform(lab.get_position()) * 72 / fig.dpi
        report["panels"].append(
            dict(
                id=k, bbox_pt=[x, H - bot, r, H - y], panel_label_anchor_pt=list(anchor)
            )
        )
    Path("qa/" + name + "_layout.json").write_text(json.dumps(report, indent=2))
    for ext in ("pdf", "svg"):
        fig.savefig(
            "figures/" + name + "." + ext,
            dpi=600 if ext == "png" else 300,
            facecolor="white",
        )
    svg = Path("figures/" + name + ".svg")
    svg.write_text(
        svg.read_text().replace(
            "font-family: 'Liberation Sans'",
            "font-family: Arial, Helvetica, 'Liberation Sans', sans-serif",
        )
    )
    fig.savefig("qa/" + name + ".png", dpi=158)
    plt.close(fig)


def stack(x, y, w, h, row):
    cursor = x
    for k, col in zip(states, statescol):
        dx = w * row[k] / row["n"]
        if dx:
            box(cursor, y - h / 2, dx, h, col)
        cursor += dx


def a():
    panel(
        "a", 4, 8, "Recurrence and enrichment in isolate genomes", 249, min(140, H - 2)
    )
    dat = source("5a")
    vals = dat.iloc[:, 1:5].sum().tolist()
    assert all(a >= b >= 0 for a, b in zip(vals, vals[1:]))
    rows = [["All groups"] + vals] + dat.iloc[:, :5].values.tolist()
    export = pd.DataFrame(
        rows,
        columns=[
            "screening_group",
            "MAG_enriched",
            "recurred",
            "informative",
            "isolate_enriched",
        ],
    )
    export["recurrence_percent"] = 100 * export.recurred / export.MAG_enriched
    export["enrichment_percent"] = 100 * export.isolate_enriched / export.informative
    export.to_csv("source_data/5a_display.tsv", sep="\t", index=False)
    T(4, 23, "CA group", 6.4, gray, True)
    mid(101, 23, "Recurred / MAG-enriched", 6.7, green, True)
    mid(204, 23, "Enriched / informative", 6.7, navy, True)
    line(4, 29, 249, 29, "#BFCFD8", 0.5)
    for i, (name, M, R, I, E) in enumerate(rows):
        y = 37.7 + 12.7 * i + 2.1 * (i > 0) + 2.7 * (i > 3)
        if i == 0:
            box(3, 30.4, 246, 14.4, "#F0F5F8", z=0)
        if i == 4:
            line(4, y - 7.7, 249, y - 7.7, rule, 0.45, (0, (1.8, 1.7)))
        T(4, y, name, 6.35, ink, i == 0)
        for n, den, x, color in [(R, M, 54, green), (E, I, 156, navy)]:
            v = n / den
            w = 33.4
            box(x, y - 3.45, w, 6.9, "#E3EBF0")
            if n:
                box(x, y - 3.45, w * v, 6.9, color, z=3)
            vt = f"{v * 100:.1f}%" if 0 < v < 1 else f"{v * 100:.0f}%"
            end(x + 53.3, y, vt, 6.25, color if n else gray, bool(n))
            end(x + 93.0, y, f"{n:,}/{den:,}", 6.15, ink, i == 0)


def standalone():
    global W
    before = W
    W = 253
    begin(139)
    a()
    save("Figure_5a")
    W = before


def b():
    panel("b", 260, 8, "Location of CA candidates by metabolic region", 515, 140)
    for x, label, col in zip(
        [260, 287, 371, 429],
        ["Local", "Distal, same replicon", "Other replicon", "Undetected"],
        statescol,
    ):
        legend(x, 22, col, label, 6.2)
    point(263, 34, "D", 4.5, "white", ink, 0.6)
    T(269, 34, "Equal weight per genus", 6.3)
    end(514, 34, "Local / all (%)", 6.2, gray, True)
    x = 328
    w = 121
    for i, (_, row) in enumerate(source("5b").iterrows()):
        y = 50 + i * 15.7 + (4 if i >= 2 else 0)
        T(260, y, row.region, 6.5)
        stack(x, y, w, 10.7, row)
        point(x + w * row.genus_mean / 100, y, "D", 5.3, "white", ink, 0.78)
        if row.marker == "CynS":
            mid(x + 24.8, y, f"{row.genus_mean:.1f}%", 5.65, "white", True)
        end(514, y, f"{row.local}/{row.n} ({row.percent:.1f}%)", 6.45)
    line(260, 75.5, 515, 75.5, rule, 0.5, (0, (2, 2)))
    axis(
        125,
        lambda t: x + w * t / 100,
        [0, 25, 50, 75, 100],
        ["0", "25", "50", "75", "100%"],
    )


def c():
    panel("c", 4, 151, "PF00484 β-CA near cyanase-like genes", 203, 395)
    T(4, 169, "Genus", 6.25, gray, True)
    mid(71, 169, "Local / all", 6.05, gray, True)
    mid(103, 169, "Location", 6.05, gray, True)
    mid(164, 169, "Nearest β-CA", 6.25, gray, True)
    df = source("5c_loci")
    jitter = []
    fx = lambda t: 129 + 68 * np.log10(t) / np.log10(5000)
    box(127, 178, fx(10) - 127, 190, "#E9F5FA", z=0)
    line(fx(10), 178, fx(10), 368, blue, 0.53, (0, (2, 1.7)))
    for i, (_, row) in enumerate(source("5c").iterrows()):
        y = 185 + i * 17.05 + 4.5 * (i == 10)
        T(4, y, row.group, 6.48, ink, i < 2, it=i < 10)
        end(83, y, f"{row.local}/{row.n}", 6.35, ink, i < 2)
        stack(88, y, 31, 8.7, row)
        d = (
            df[df.group.eq(row.group) & df.pf_nearest.ne("")]
            .sort_values("window")
            .copy()
        )
        v = d.pf_nearest.astype(float).to_numpy()
        xx = fx(v)
        dy = np.zeros(len(v))
        for key in np.unique(np.round(xx / 1.8)):
            idx = np.where(np.round(xx / 1.8) == key)[0]
            if len(idx) > 1:
                dy[idx] = np.linspace(-5.5, 5.5, len(idx))
        ax.scatter(
            xx,
            y + dy,
            s=3.5,
            c=np.where(v <= 10, blue, "#193F62"),
            alpha=0.57,
            lw=0,
            zorder=6,
        )
        jitter.extend(zip(d.window, dy))
    line(4, 348.5, 201, 348.5, rule, 0.5)
    axis(369, lambda t: 88 + 0.31 * t, [0, 100], ["0", "100"])
    mid(103, 386, "Loci (%)", 6.5, gray)
    axis(369, fx, [1, 10, 100, 1000, 5000], ["1", "10", "100", "1k", "5k"])
    mid(163, 386, "CDS positions", 6.5, gray)
    save_data = pd.DataFrame(jitter, columns=["window", "vertical_offset_pt"])
    save_data.to_csv("source_data/5c_offsets.tsv", sep="\t", index=False)


def d():
    panel("d", 214, 151, "Two metabolic systems on each of 18 chromosomes", 515, 395)
    for x, k, n in [
        (214, "CsoSCA", "CsoSCA"),
        (254, "CsoS2", "CsoS2"),
        (285, "CbbL", "Rubisco L"),
        (325, "CbbS", "Rubisco S"),
        (365, "BMCP", "PF03319"),
        (403, "CynS", "CynS-like"),
        (443, "CynR", "CynR"),
        (473, "Other", "Other CDS"),
    ]:
        legend(x, 164, palette[k], n, 6.05)
    t = read("5d_chromosomes")
    w = source("5d")
    X = [318, 420]
    step = 13.49
    T(214, 180, "Species and strain", 6.45, gray, True)
    for x, title in zip(
        X,
        [
            f"α-Carboxysome ({t.CsoS2_local.sum()}/{t.CsoS2_windows.sum()} local)",
            f"Cyanase-like ({t.CynS_local.sum()}/{t.CynS_windows.sum()} local)",
        ],
    ):
        mid(x + 3.5 * step, 178, title, 6.45, ink, True)
        for j in range(-2, 5):
            mid(
                x + (j + 2.5) * step,
                188,
                ("−" + str(-j) if j < 0 else f"+{j}" if j else "0"),
                5.85,
                gray,
                j == 0,
            )
    row = 0
    for i, r in enumerate(t.itertuples()):
        n = max(r.CsoS2_windows, r.CynS_windows)
        y = 199 + row * 8.57
        yc = y + (n - 1) * 8.57 / 2
        name = r.species.split()
        lab = name[0][0] + ". " + " ".join(name[1:])
        if r.CynS_local > 0:
            box(213, y - 4.18, 302, 8.36, "#FCF1F4", z=0)
        T(214, yc, lab, 6.35, red if r.CynS_local > 0 else ink, False, it=True)
        end(
            312, yc, r.strain, 6.15, red if r.CynS_local > 0 else gray, r.CynS_local > 0
        )
        for k, x in zip(["CsoS2", "CynS"], X):
            sub = w[w.seq.eq(r.chromosome) & w.marker.eq(k)]
            windows = list(sub.groupby("window", sort=False))
            for j, (_, tab) in enumerate(windows):
                yy = yc if len(windows) == 1 else y + j * 8.57
                for g in tab.itertuples():
                    arrow(
                        x + (g.rel + 2) * step + 0.44,
                        yy,
                        step - 0.94,
                        5.95,
                        g.same_strand,
                        g.kind,
                    )
            if len(windows) > 1:
                for yy in (y, y + 8.57):
                    line(x - 2.9, yy, x - 1.1, yy, gray, 0.48)
                line(x - 2.9, y, x - 2.9, y + 8.57, gray, 0.48)
        row += n
    assert row == 21
    arrow(214, 386, 10, 5.8, False, "Alpha")
    T(228, 386, "Putative α-CA on the opposite strand", 6.35, red)
    T(369, 386, "Brackets join loci on the same chromosome", 6.22, gray)


def ribbon(a, b, c, d, y1, y2, val):
    # Coordinates are in genomic order, not scaled by protein length
    ym = (y1 + y2) / 2
    p = MPath(
        [
            (a, y1),
            (a, ym),
            (c, ym),
            (c, y2),
            (d, y2),
            (d, ym),
            (b, ym),
            (b, y1),
            (a, y1),
        ],
        [1, 4, 4, 4, 2, 4, 4, 4, 79],
    )
    ax.add_patch(
        PathPatch(
            p, facecolor="#438EA9", alpha=0.07 + 0.58 * (val - 30) / 70, lw=0, zorder=2
        )
    )


def e():
    panel("e", 4, 405, "Paired α-carboxysome regions on six chromosomes", 515, 680)
    for x, k, n in [
        (4, "CbbL", "Rubisco L"),
        (49, "CbbS", "Rubisco S"),
        (94, "CsoS2", "CsoS2"),
        (128, "CsoSCA", "CsoSCA"),
        (170, "BMCP", "PF03319"),
        (213, "BMCHT", "PF00936"),
        (256, "CbbQ", "CbbQ-like"),
        (300, "Other", "Other CDS"),
    ]:
        legend(x, 419, palette[k], n, 6.4)
    box(348, 416.3, 7.4, 5.4, "white", red, 0.8, 5, (0, (1.45, 0.8)))
    T(359, 419, "Shell pseudogene", 6.35, red)
    t = read("6_features")
    lk = source("5e_alignments")
    ids = read("6_identity").set_index("strain")
    dx = 28.0 / 1000
    pos = lambda p: 191 + p * dx
    line(479, 419, 507, 419, ink, 1.05)
    end(474, 419, "1 kb", 6.5)
    T(4, 435, "Species and strain", 6.45, gray, True)
    end(122, 435, "csoS2 (Mb)", 6.4, gray, True)
    for i, k in enumerate(
        ids.reset_index().sort_values(["local_windows", "species", "strain"]).strain
    ):
        y = 456 + i * 36.2 + (5 if i > 3 else 0)
        nm = ids.loc[k].species.split()
        T(4, y - 4.3, nm[0], 6.7, it=True)
        T(4, y + 4.3, nm[1], 6.7, it=True)
        end(79, y, k, 6.5, ink, True)
        tab = t[t.strain.eq(k)]
        rows = [tab[tab.row_in_pair.eq(i)].set_index("rel") for i in (1, 2)]
        for j, tt in enumerate(rows):
            yy = y + (-9 if j == 0 else 9)
            end(122, yy, f"{tt.loc[0, 'lo'] / 1e6:.2f}", 6.55, gray)
            line(pos(tt.start.min()), yy, pos(tt.end.max()), yy, gray, 0.4)
            for rel, g in tt.iterrows():
                arrow(
                    pos(g.start), yy, (g.end - g.start) * dx, 8.6, g.same_strand, g.kind
                )
        for pair in lk[lk.strain.eq(k) & lk.draw].itertuples():
            u, v = rows[0].loc[pair.upper_rel], rows[1].loc[pair.lower_rel]
            c, d = pos(v.start), pos(v.end)
            if u.same_strand != v.same_strand:
                c, d = d, c
            ribbon(pos(u.start), pos(u.end), c, d, y - 7.0, y + 7.0, pair.identity_pct)
            if pair.upper_rel in [-2, 0] and pair.lower_rel == pair.upper_rel:
                lab = (
                    "100%"
                    if pair.identical_translation
                    else f"{pair.identity_pct:.1f}%"
                )
                mid(
                    pos((u.start + u.end + v.start + v.end) / 4),
                    y,
                    lab,
                    5.75,
                    "#123F57",
                    pair.identical_translation,
                )
    line(4, 583, 514, 583, rule, 0.6)
    T(4, 670, "Amino acid identity", 6.45, gray, True)
    end(82, 670, "30%", 6.25, gray)
    for j in range(100):
        box(
            86 + j * 0.70,
            667,
            0.74,
            6,
            mpl.colors.to_hex(
                1
                - (1 - np.array(mpl.colors.to_rgb("#438EA9"))) * (0.07 + 0.58 * j / 99)
            ),
        )
    T(160, 670, "100%", 6.25, gray)
    end(514, 670, "Labels show identity for Rubisco L and CsoS2.", 6.3, gray)


def main():
    standalone()
    begin(681)
    a()
    b()
    c()
    d()
    e()
    save("Figure_5")


def supplement():
    begin(273)
    panel(
        "a",
        4,
        9,
        "Distance from metabolic markers to the nearest CA candidate on the same replicon",
        515,
        267,
    )
    df = source("S12a")
    cols = [navy, green, "#B96214", "#7F5C9F", "#566778"]
    left, right, top, bot = 39, 361, 51, 230
    X = lambda v: left + (right - left) * np.log10(1 + np.asarray(v)) / np.log10(5001)
    Y = lambda p: bot - (bot - top) * np.asarray(p) / 100
    for j in range(0, 101, 20):
        line(left, Y(j), right, Y(j), light, 0.54)
        end(left - 5, Y(j), j, 7)
    box(left, top, X(1) - left, bot - top, "#E3F2F9", z=0)
    line(X(9), top, X(9), bot, gray, 0.58, (0, (3, 2)))
    T(left, 35, "0–1 intervening CDSs", 6.65, navy, True)
    line((left + X(1)) / 2, 41, (left + X(1)) / 2, 49, navy, 0.55)
    T(X(9) + 4, 44, "Local limit", 6.55, gray)
    line(left, top, left, bot, gray, 0.55)
    axis(
        bot,
        X,
        [0, 1, 2, 4, 9, 20, 50, 100, 500, 1000, 5000],
        ["0", "1", "2", "4", "9", "20", "50", "100", "500", "1,000", "5,000"],
        6.6,
    )
    mid(
        (right + left) / 2,
        253,
        "Intervening CDSs to the nearest CA candidate",
        7.45,
        ink,
    )
    mid(
        9,
        (bot + top) / 2,
        "Cumulative fraction of assessed regions (%)",
        7.4,
        ink,
        rotation=90,
    )
    T(375, 52, "Metabolic region", 6.95, ink, True)
    end(514, 52, "Same replicon / all", 6.4, gray, True)
    for i, (k, L, col) in enumerate(zip(order, names, cols)):
        dat = df[df.marker == k]
        x = dat.gap.to_list()
        yy = dat.percentage.to_list()
        xx = np.r_[x, 5000]
        ys = np.r_[yy, yy[-1]]
        style = ["-", "-", "-", "-", "-"][i]
        ax.step(X(xx), Y(ys), where="post", lw=1.35, color=col, zorder=4, ls=style)
        point(right, Y(ys[-1]), "o", 3.6, col, "white", 0.34)
        point(X(0), Y(yy[0]), "o", 3.8, col, "white", 0.34)
        yy = 69 + 18 * i
        line(375, yy, 386, yy, col, 1.6)
        T(390, yy, L, 6.95)
        end(
            514, yy, f"{dat.same_replicon.iloc[0]}/{dat.all_regions.iloc[0]}", 6.95, ink
        )
    line(375, 157, 514, 157, rule, 0.5)
    T(375, 173, "344 of 355 (96.9%)", 10, navy, True)
    T(375, 187, "regions with a local CA candidate had", 7.05)
    T(375, 198, "at most one intervening CDS.", 7.05)
    T(375, 219, "Nine intervening CDSs correspond to", 6.8, gray)
    T(375, 230, "a distance of 10 CDS positions.", 6.8, gray)
    save("Supplementary_Figure_12")


if __name__ == "__main__":
    main()
    supplement()
