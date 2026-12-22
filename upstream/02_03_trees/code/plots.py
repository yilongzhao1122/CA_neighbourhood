from plotlib import *
import core as m
from core import rd, groups, labels, snames
from matplotlib.patches import Arc
from matplotlib.collections import PatchCollection

w = 183


def page(h):
    fig = plt.figure(figsize=(w / 25.4, h / 25.4), dpi=200)
    fig.hh = h
    return fig


def panel(fig, label, x, y, W, H, heading="", fs=7.8):
    a = fig.add_axes([x / w, 1 - (y + H) / fig.hh, W / w, H / fig.hh], label=label)
    a.set_xlim(0, W)
    a.set_ylim(H, 0)
    a.axis("off")
    text(a, 0.1, 2, label, 9, bold=True)
    if heading:
        text(a, 5.4, 2, heading, fs, bold=True)
    return a


green = ["#f1f3f5", "#c8e8dd", "#86cfc1", "#3aa9a1", "#157979", "#0b4658"]
blue = ["#f1f3f5", "#e2dcf1", "#b6b4e3", "#8983c5", "#6756a4", "#392368"]
lev = [0, 0.1, 1, 10, 50]


def color(v, pal=green):
    return pal[int(np.digitize(v, lev, right=True))]


def pct(v):
    return (
        "0" if not v else ("<0.01" if v < 0.01 else f"{v:.2f}" if v < 1 else f"{v:.1f}")
    )


def fillcell(a, x, y, W, H, v, pal=green, sz=6.35):
    box(a, x - W / 2, y - H / 2, W, H, color(v, pal))
    text(a, x, y, pct(v), sz, "center", c="white" if v > 10 else ink)


order = rd("phylum_order")
tax = rd("S5_phylum").query('subset=="all"')
vals = tax.pivot(index="phylum", columns="group", values="percent")
ngen = tax[tax.group == "any"].set_index("phylum").screened
split = (
    rd("S8_phylum")
    .set_index("phylum")
    .drop(columns=["marker", "screened"])
    .div(ngen, axis=0)
    * 100
)
parts = rd("S7_groups")
top = (
    parts.sort_values(["GTDB_genomes", "column"], ascending=[False, True])
    .drop_duplicates("tree")
    .set_index("tree")
    .loc[trees]
    .column.to_list()
)
extra = [27, 65, 68]
traces = top + extra


def globalplot():
    fig = page(136)
    c = panel(
        fig,
        "e",
        1.7,
        2.0,
        179,
        132,
        "GTDB species trees collapsed to 183 bacterial and 21 archaeal phyla",
    )
    text(c, 179, 2, "GTDB release 226    |    97,808 MAGs", 7.1, "right", c=grey)
    x0 = 71.7
    y0 = 64.6
    R = 29.6
    gap = 328 / 204

    def xy(z, r):
        return x0 + r * np.cos(np.deg2rad(z)), y0 - r * np.sin(np.deg2rad(z))

    def arc(r, start, stop, col, lw=0.45):
        z = np.linspace(
            np.deg2rad(start), np.deg2rad(stop), max(5, int(abs(start - stop)))
        )
        c.plot(
            x0 + r * np.cos(z), y0 - r * np.sin(z), lw=lw, c=col, solid_capstyle="round"
        )

    tags = []
    selected = "Pseudomonadota Desulfobacterota Myxococcota Acidobacteriota Bacteroidota Verrucomicrobiota Planctomycetota Actinomycetota Bacillota Cyanobacteriota Campylobacterota Halobacteriota Thermoproteota Hadarchaeota Chloroflexota Patescibacteriota Asgardarchaeota Thermoplasmatota".split()
    blocks = []
    fc = []
    for z0, marker, co in [
        (75, "bac120", "#37586c"),
        (75 - 183 * gap - 4, "ar53", "#994b32"),
    ]:
        t = Phylo.read(m.trees / (marker + "_phyla.nwk"), "newick")
        tips = [q.name for q in t.get_terminals()]
        assert tips == order.loc[order.marker == marker, "phylum"].tolist()
        ang = {nm: z0 - gap * k for k, nm in enumerate(tips)}

        def walk(n):
            if not n.clades:
                return (ang[n.name], R, 1)
            sub = [walk(i) for i in n.clades]
            size = sum(x[2] for x in sub)
            rad = R - (R - 4.4) * np.log(size) / np.log(len(tips))
            a1 = sub[0][0]
            a2 = sub[-1][0]
            arc(rad, a1, a2, co, 0.55)
            for theta, r, k in sub:
                rule(c, *xy(theta, rad), *xy(theta, r), co, 0.51)
            return (a1 + a2) / 2, rad, size

        walk(t.root)
        arc(R + 0.45, z0 + gap * 0.49, z0 - gap * (len(tips) - 0.51), co, 1.1)
        for ph in tips:
            z = ang[ph]
            if ph in selected:
                tags.append((ph, z, co))
            for j in range(21):
                col = (
                    color(vals.loc[ph, groups[j]])
                    if j < 9
                    else color(split.loc[ph, str(traces[j - 9])], blue)
                )
                r = (
                    R
                    + 1.87
                    + 1.12 * j
                    + (0.67 if j >= 9 else 0)
                    + (0.52 if j >= 18 else 0)
                )
                blocks.append(
                    Wedge((x0, y0), r, -z - 0.466 * gap, -z + 0.466 * gap, width=1.027)
                )
                fc.append(col)
    c.add_collection(
        PatchCollection(blocks, facecolor=fc, linewidth=0, edgecolor="none", zorder=2)
    )
    # Align ring numbers with every third track and label the two disconnected domains.
    for j in [0, 3, 6, 9, 12, 15, 18, 20]:
        rad = R + 1.35 + 1.12 * j + (0.67 if j >= 9 else 0) + (0.52 if j >= 18 else 0)
        rule(c, *xy(76.2, rad), *xy(80.0, rad), grey, 0.41)
        text(
            c,
            *xy(82.65, rad),
            str(j + 1),
            5.9,
            "center",
            True,
            teal if j < 9 else "#6455a6",
        )
    for side in [-1, 1]:
        keep = sorted(
            [
                (xy(z, 55.7)[1], ph, z, co)
                for ph, z, co in tags
                if np.sign(np.cos(np.deg2rad(z))) == side
            ]
        )
        adj = np.array([k[0] for k in keep])
        adj = np.clip(adj, 10, 118.6)
        for k in range(1, len(adj)):
            adj[k] = max(adj[k - 1] + 3.38, adj[k])
        for k in range(len(adj) - 2, -1, -1):
            adj[k] = min(adj[k], adj[k + 1] - 3.38)
        for (y, ph, z, co), q in zip(keep, adj):
            x, y = xy(z, 55.62)
            space = max(np.sqrt(max(0, 56.55**2 - (q - y0) ** 2)), abs(x - x0)) + 1.35
            tx = x0 + side * space
            tx = (
                min(tx, 144 - len(ph) * 1.075) if side > 0 else max(tx, len(ph) * 1.055)
            )
            c.plot(
                [*([xy(z, 55.1)[0]]), x, tx], [xy(z, 55.1)[1], y, q], color=co, lw=0.48
            )
            text(
                c,
                tx + side * 0.65,
                q,
                ph,
                6.32,
                "left" if side == 1 else "right",
                False,
                co,
            )
    x1 = 145.7
    text(c, x1, 9.1, "GTDB species trees", 7.05, bold=True)
    for j, (name, col) in enumerate([("Bacteria", "#37586c"), ("Archaea", "#994b32")]):
        rule(c, x1, 13.4 + j * 3.9, x1 + 4.2, 13.4 + j * 3.9, col, 1.55)
        text(c, x1 + 5.4, 13.4 + j * 3.9, name, 6.6)
    text(c, x1, 23.1, "Screening groups", 7.08, bold=True, c=teal)
    for j, name in enumerate(labels):
        text(c, x1 + 2.6, 27.6 + j * 3.93, str(j + 1), 6.52, "right", True, teal)
        text(c, x1 + 4.9, 27.6 + j * 3.93, name, 6.55)
    text(c, x1, 65.2, "Terminal groups", 7.08, bold=True, c="#62509a")
    s = [
        "α / HHQ",
        "β (PF00484), CAS2",
        "β (CsoSCA)",
        "γ",
        "δ-like",
        "ζ-like",
        "θ/LCIB-like",
        "ι-like (PF27546)",
        "ι-like (LCIP63)",
        "β, CcaA",
        "γ, Cam",
        "γ, CamH",
    ]
    for j, name in enumerate(s):
        y = 69.8 + 3.98 * j + (1.45 if j >= 9 else 0)
        text(c, x1 + 2.6, y, str(j + 10), 6.45, "right", True, "#62509a")
        text(c, x1 + 4.9, y, name, 6.55)
    text(c, 0, 126.5, "MAGs in each phylum (%)", 6.85, bold=True)
    for j, (lc, uc, caption) in enumerate(
        zip(green, blue, ["0", ">0–0.1", ">0.1–1", ">1–10", ">10–50", ">50–100"])
    ):
        x = 35 + j * 16
        box(c, x, 123.8, 5.6, 2.35, lc)
        box(c, x, 126.35, 5.6, 2.35, uc)
        text(c, x + 6.4, 126.3, caption, 6.35)
    text(c, 179, 126.3, "Rings numbered from the inside", 6.5, "right", c=grey)
    save(fig, "Figure_2")


if __name__ == "__main__":
    globalplot()
