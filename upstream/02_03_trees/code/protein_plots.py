from plots import *
from collections import Counter
from matplotlib.patches import Patch

cols = {
    "Pseudomonadota": "#2074ad",
    "Bacteroidota": "#dd643b",
    "Cyanobacteriota": "#0b9f99",
    "Acidobacteriota": "#8158b4",
    "Bacillota": "#b22e70",
    "Desulfobacterota": "#b38912",
    "Planctomycetota": "#839b34",
    "Verrucomicrobiota": "#6375d2",
    "Halobacteriota": "#a33028",
    "Other bacteria": "#455164",
    "Other archaea": "#ef9380",
    "No GTDB data": "#cbd1d6",
}
which = order.set_index("phylum").marker.to_dict()


def label(k):
    if k in cols:
        return k
    if k == "Outside GTDB subset":
        return "No GTDB data"
    return "Other archaea" if which[k] == "ar53" else "Other bacteria"


def aggregate(c):
    d = Counter()
    for k, v in c.items():
        d[label(k)] += v
    return d


mat = rd("S8_edge_hosts")
q = rd("S8_phylum").set_index("phylum")


def rad(a, t):
    path = root / "protein" / "trees" / (t + "_core50.nwk")
    rt, kids, seq, indices, below, alltips = orientation(path)
    n = len(seq)
    x0 = 29.25
    y0 = 34
    R = 20.78
    E = edges[edges.tree == t]
    ekeys = {frozenset(v.tips.split(",")): v.edge for v in E.itertuples()}
    host = {
        k: dict(zip(h.phylum, h.occurrences))
        for k, h in mat[mat.tree == t].groupby("display_edge")
    }
    for v in E.itertuples():
        assert v.occurrences == sum(host.get(v.edge, {}).values())
    H = parts[parts.tree == t]
    text(
        a,
        29.25,
        6.05,
        f"{int(sums.loc[t, 'loci']):,} loci   ·   {int(sums.loc[t, 'assigned']):,} assigned",
        6.52,
        "center",
        c=grey,
    )
    gap = 2 * pi / n
    rotation = pi / 2 + pi * 0.115

    def angle(i):
        return rotation - i * gap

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

    def radius(k):
        return 1.05 + (R - 1.05) * (1 - (k / n) ** 0.41) / (1 - (1 / n) ** 0.41)

    sector(R + 1.1, R + 1.99, -0.5, n - 0.5, "#eef1f4")
    for h in H.itertuples():
        ids = sorted(seq.index(u) for u in h.tips.split(","))
        assert ids[-1] - ids[0] + 1 == len(ids)
        i, j = ids[0] - 0.41, ids[-1] + 0.41
        sector(
            max(6, radius(len(ids)) - 0.7),
            R + 0.87,
            i,
            j,
            "#ebf2f6" if h.recurrent else "#faf0e5",
        )
        sector(R + 1.1, R + 1.99, i, j, teal if h.recurrent else ochre)
        vv = q[str(h.column)]
        co = aggregate(vv[vv > 0].to_dict())
        if not co:
            sector(R + 2.25, R + 3.88, i, j, cols["No GTDB data"])
        z = i
        assert sum(co.values()) == h.GTDB_genomes
        for k in cols:
            if co[k]:
                e = z + (j - i) * co[k] / sum(co.values())
                sector(R + 2.25, R + 3.88, z, e, cols[k])
                z = e
        if h.column in traces:
            turn = angle((i + j) / 2)
            x, y = pos(R + 6.08, turn)
            text(
                a,
                x,
                y,
                str(traces.index(h.column) + 10),
                6.1,
                "center",
                True,
                "#513481",
            )
    observed = set()

    def branch(node, parent, r):
        if not kids[node]:
            return
        angles = [angle(indices[x]) for x in kids[node]]
        z = np.linspace(angles[-1], angles[0], 100 if node is rt else 26)
        a.plot(
            x0 + r * np.cos(z),
            y0 - r * np.sin(z),
            lw=0.47,
            color="#82939d",
            solid_capstyle="round",
        )
        for child, theta in zip(kids[node], angles):
            b = below(child, node)
            r2 = radius(len(b))
            key = min((b, alltips - b), key=lambda u: (len(u), sorted(u)))
            observed.add(key)
            hits = host.get(ekeys[key], {})
            counts = sum(hits.values())
            p = aggregate({k: v for k, v in hits.items() if k != "Outside GTDB subset"})
            if counts == 0:
                col = "#a4b0b9"
            elif not p:
                col = cols["No GTDB data"]
            else:
                dom, amt = p.most_common(1)[0]
                col = cols[dom] if 2 * amt > sum(p.values()) else "#181c25"
            width = [0.38, 0.62, 0.96, 1.35][np.digitize(counts, [1, 10, 100])]
            rule(a, *pos(r, theta), *pos(r2, theta), col, width)
            branch(child, node, r2)

    branch(rt, None, 1.05)
    assert observed == set(ekeys)
    for i, l in enumerate(seq):
        if l.startswith("R_"):
            a.scatter(
                *pos(R + 0.56, angle(i)),
                s=5.7,
                marker="D",
                c=ink,
                linewidths=0,
                zorder=6,
            )


def proteinfig():
    fig = page(210.6)
    for k, tree in enumerate(trees):
        j = k % 3
        i = k // 3
        ax = panel(fig, chr(97 + k), 1.7 + 60.2 * j, 1.2 + 61.6 * i, 58.5, 61.2)
        text(ax, 29.25, 2.03, tn[tree], 7.55, "center", True)
        rad(ax, tree)
    for k, (lab, c) in enumerate(cols.items()):
        x = [2, 32.7, 62.3, 92.95, 124.6, 154.6][k % 6]
        y = 187.3 + k // 6 * 4.15
        swatch(fig, x, y, 3.3, 2.07, c)
        point(fig, x + 4.15, y, lab, 6.42)
    y = 196.42
    swatch(fig, 2, y, 3.3, 1.65, "#181c25")
    point(fig, 6.15, y, "No majority", 6.45)
    point(fig, 32.7, y, "Domain counts", 6.42, True)
    for k, lbl in enumerate(["0", "1–9", "10–99", "≥100"]):
        x = [55, 64, 76.5, 90][k]
        fig.add_artist(
            Line2D(
                [x / 183, (x + 4) / 183],
                [1 - y / fig.hh] * 2,
                color=grey,
                lw=[0.38, 0.62, 0.96, 1.35][k],
                transform=fig.transFigure,
            )
        )
        point(fig, x + 5, y, lbl)
    fig.add_artist(
        Line2D(
            [106.6 / 183],
            [1 - y / fig.hh],
            marker="D",
            ms=3.2,
            markeredgewidth=0,
            color=ink,
            transform=fig.transFigure,
        )
    )
    point(fig, 109, y, "Reference")
    point(fig, 125.9, y, "10–21", 6.5, True, c="#513481")
    point(fig, 133.2, y, "Terminal groups in Fig. 2e", 6.45)
    y = 201.2
    point(fig, 2, y, "Inner ring", 6.5, True)
    swatch(fig, 15, y, 3.3, 1.65, teal)
    point(fig, 19.2, y, "Split supported in all four alternative trees")
    swatch(fig, 64.6, y, 3.3, 1.65, ochre)
    point(fig, 68.8, y, "Supported in fewer than four")
    point(fig, 105.8, y, "Outer ring", 6.5, True)
    point(fig, 118.1, y, "Taxonomic composition of each group")
    point(
        fig,
        2,
        206.4,
        "Colour indicates the majority taxonomic category among GTDB domain occurrences on an edge. Branch lengths are schematic.",
        6.55,
        c=grey,
    )
    save(fig, "Figure_3")


if __name__ == "__main__":
    proteinfig()
