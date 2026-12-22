from pathlib import Path
import os, io, sys, fitz, numpy as np, pandas as pd, matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt, seaborn as sns
from scipy.stats import gaussian_kde
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.font_manager import FontProperties, findfont
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

os.chdir(Path(__file__).resolve().parent)
out = Path("export")
out.mkdir(exist_ok=True)
base = fitz.open("base.pdf")
doc = fitz.open()
C = "#1B7878"
B = "#0072B2"
O = "#C06534"
N = "#253E56"
G = "#617487"
L = "#B8C4CB"
F = "#EEF3F5"
R = "#FDF2EB"
D = "#172F40"
font = (
    "Liberation Sans"
    if any(x.name == "Liberation Sans" for x in mpl.font_manager.fontManager.ttflist)
    else "Arial"
)
pdfmetrics.registerFont(TTFont("leg", findfont(font)))
sns.set_theme(style="white", font=font)
mpl.rcParams.update(
    {
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "font.size": 7,
        "axes.labelsize": 7,
        "axes.edgecolor": L,
        "text.color": D,
        "axes.labelcolor": N,
        "xtick.color": G,
        "ytick.color": D,
        "xtick.labelsize": 6.3,
        "ytick.labelsize": 6.5,
        "axes.linewidth": 0.5,
        "lines.linewidth": 1,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.spines.bottom": False,
        "grid.linewidth": 0.35,
        "grid.color": "#DFE6E9",
        "axes.axisbelow": True,
        "xtick.major.pad": 1,
        "ytick.major.pad": 2,
        "xtick.major.size": 1.6,
        "ytick.major.size": 0,
        "svg.fonttype": "none",
    }
)
W = 180 * 72 / 25.4


def csv(s):
    return pd.read_csv("d/" + s + ".csv", keep_default_na=False)


def tab(s):
    return pd.read_csv("d/" + s + ".tsv", sep="\t", float_precision="round_trip")


def txt(x, y, s, z=6.7, col=D, b=False, ha="left"):
    fig.text(
        x / W,
        1 - y / H,
        s,
        fontsize=z,
        color=col,
        ha=ha,
        va="center",
        weight="bold" if b else "normal",
    )


def hd(y, id, title):
    txt(13, y, id, 8, C, True)
    txt(13, y + 16, title, 11.8, N, True)


def page(h, id, title):
    global fig, H, clips
    H = h
    fig = plt.figure(figsize=(W / 72, H / 72))
    clips = []
    hd(14, id, title)


def panel(x, y, k, s):
    txt(x, y, k, 9, N, True)
    txt(x + 12, y, s, 8, N, True)


def box(x, y, w, h):
    gs = fig.add_gridspec(
        1, 1, left=x / W, right=(x + w) / W, bottom=1 - (y + h) / H, top=1 - y / H
    )
    a = fig.add_subplot(gs[0])
    a.patch.set_alpha(0)
    return a


def rows(a, lab, lo, hi, ticks=None):
    a.set(ylim=(len(lab) - 0.5, -0.5), xlim=(lo, hi))
    a.set_yticks(range(len(lab)), lab)
    if ticks is not None:
        a.set_xticks(ticks)
        a.grid(axis="x")
    else:
        a.set_xticks([])
    return a


def label(a, x, y, s, c=D, z=6.4, ha="center", b=False, **kw):
    a.text(
        x,
        y,
        s,
        ha=ha,
        va="center",
        fontsize=z,
        color=c,
        weight="bold" if b else "normal",
        clip_on=False,
        **kw,
    )


def mark(a, x, y, c=C, s=20, m="o", fill=True, **kw):
    a.scatter(
        x,
        y,
        s,
        marker=m,
        facecolor=c if fill else "white",
        edgecolor=c,
        lw=0.85,
        zorder=5,
        clip_on=False,
        **kw,
    )


def key(x, y, label_, c=C, m="o", fill=True):
    ax = box(x, y - 3, 6, 6)
    ax.set(xlim=(0, 1), ylim=(0, 1))
    ax.axis("off")
    mark(ax, 0.5, 0.5, c, 17, m, fill)
    txt(x + 9, y, label_, 6.4)


def legend(y, items, z=7.1):
    for k, s in items:
        txt(13, y, k, z, C, True)
        line = ""
        for word in s.split() + [""]:
            if word and pdfmetrics.stringWidth(line + " " + word, "leg", z) < W - 50:
                line = (line + " " + word).strip()
            else:
                txt(36, y, line, z)
                y += z * 1.32
                line = word
        y += 2.6
    if y > H + 2:
        print("OVERFLOW", y, H)
    return y


def crop(i, rect, x, y, w):
    rr = fitz.Rect(rect)
    h = w * rr.height / rr.width
    clips.append((i, rr, fitz.Rect(x, y, x + w, y + h)))
    return y + h


def finish(name):
    buf = io.BytesIO()
    fig.savefig(buf, format="pdf", transparent=True)
    plt.close(fig)
    f = fitz.open(stream=buf.getvalue(), filetype="pdf")
    p = f[0]
    for i, r, dest in clips:
        p.show_pdf_page(dest, base, i, clip=r, overlay=False)
    doc.insert_pdf(f)
    f.save(out / (name + ".pdf"), garbage=4, deflate=True)
    f = fitz.open(out / (name + ".pdf"))
    p = f[0]
    assert not p.get_images() and len(p.get_text()) > 100
    if "fast" not in sys.argv:
        pix = p.get_pixmap(dpi=300)
        assert pix.width == 2126 and pix.height > 0
        pix.save(out / (name + ".png"))
    print(name, flush=True)


allm = csv("Fig2ab")
a = allm.query('scope=="All"').iloc[1:]
groups = a.group.tolist()
keys = "alpha beta gamma HHQ delta zeta theta_LCIB iota_MICAH iota_LCIP".split()
tr = csv("Fig3a-i")
trees = tr.tree.tolist()
gt = tab("S7_groups").query("GTDB_genomes>0 and loci>0")
z7 = tab("S7_groups").query("loci>0")
corr = tab("S10_correlations")
tm = corr.tree.tolist()
assert len(gt) <= len(z7) and len(tm) == len(trees)


def main3():
    page(
        835,
        "Fig. 3",
        "Taxonomic breadth of candidate lineages on nine protein domain trees",
    )
    crop(1, (34, 60, 561, 659), 9, 40, 492)
    panel(13, 613, "j", "Terminal groups spanning multiple phyla")
    panel(285, 613, "k", "MAGs in the most frequent phylum")
    key(44, 628, "≥1 GTDB MAG", B)
    key(134, 628, "≥10 GTDB MAGs", O, "D")
    key(288, 628, "Split supported in all four trees", C)
    key(399, 628, "Fewer than four", O)
    u = rows(box(76, 645, 125, 112), trees, -4, 104, [0, 25, 50, 75, 100])
    for i, t in enumerate(tm):
        if i in (1, 2):
            u.axhspan(i - 0.5, i + 0.5, fc=F, zorder=-1)
        pts = []
        for k, n in enumerate([1, 10]):
            z = gt[(gt.tree == t) & (gt.GTDB_genomes >= n)]
            v = sum(z.GTDB_phyla >= 2)
            c = [B, O][k]
            txt(
                220 + k * 34,
                645 + (i + 0.5) * 112 / 9,
                f"{v}/{len(z)}" if len(z) else "–",
                6.4,
                c,
                i in [1, 2],
                "center",
            )
            if len(z):
                x = 100 * v / len(z)
                y = i + (k - 0.5) * 0.41
                pts.append((x, y))
                mark(u, x, y, c, 14, ["o", "D"][k])
        if len(pts) == 2:
            u.plot(*zip(*pts), color=L, lw=0.9)
    u.set_xlabel("Multi-phylum groups (%)")
    z = gt.query("GTDB_phyla>=2")
    v = 100 * z.top_count / z.GTDB_genomes
    md = np.median(v)
    u = box(290, 643, 200, 114)
    u.set(xlim=(40, 102), ylim=(-0.4, 1.42))
    u.set_yticks([])
    u.set_xticks([40, 50, 60, 70, 80, 90, 100])
    u.set_xlabel("GTDB MAGs in the most frequent phylum (%)")
    u.axvline(md, ls="--", lw=0.7, color=G)
    xx = np.linspace(40, 100, 300)
    yy = gaussian_kde(v)(xx)
    u.fill_between(xx, 0.52, 0.52 + yy / yy.max() * 0.57, color="#D7EAE9")
    u.plot(xx, 0.52 + yy / yy.max() * 0.57, c=C, lw=0.8)
    q = np.percentile(v, [25, 75])
    u.plot(q, [0.38, 0.38], lw=3, c=N)
    mark(u, md, 0.38, N, 14, "o", False)
    placed = []
    for x, r in sorted(zip(v, z.recovered)):
        for dy in [0, 1, -1, 2, -2, 3, -3, 4, -4, 5, -5]:
            if all(
                ((x - x0) * 200 / 62) ** 2 + ((dy - d0) * 5.9) ** 2 > 32
                for x0, d0 in placed
            ):
                break
        placed.append((x, dy))
        mark(u, x, 0.02 + dy * 0.094, C if r == 4 else O, 13)
    label(u, md, 1.28, f"Median  {md:.1f}%", N, 7, b=True)
    label(u, 41, 0.96, f"{len(z)} groups", N, 7, "left")
    legend(
        791,
        [
            (
                "a–i",
                "Edge width reflects domain occurrences at backbone tips or placement edges. Colour identifies the majority taxonomic category. Diamonds mark references. Coloured arcs show support and taxonomic composition. Purple numbers refer to Fig. 2e. Branch lengths are schematic.",
            ),
            (
                "j,k",
                "Fractions count multi-phylum groups among eligible groups. A dash means no eligible group. Each dot in k represents one multi-phylum group. The curve summarises their distribution. The thick line spans the interquartile range.",
            ),
        ],
        6.8,
    )
    finish("Fig3")


def clustering():
    page(
        802,
        "Supplementary Fig. 4",
        "Phylogenetic signal and distances on species and protein domain trees",
    )
    panel(13, 51, "a", "Phylogenetic clustering of candidate occurrence")
    key(275, 51, "All eligible", N)
    key(365, 51, "≥90% complete, ≤5% contamination", N, "o", False)
    for j, dom in enumerate(["bac120", "ar53"]):
        x = 77 + 235 * j
        txt(x + 87, 71, ["Bacteria", "Archaea"][j], 7.3, N, True, "center")
        u = rows(
            box(x, 82, 174, 134),
            groups if j == 0 else [""] * 9,
            -0.61,
            1.22,
            [-0.5, 0, 0.5, 1],
        )
        u.set_xlabel("Fritz and Purvis’s D")
        u.axvspan(-0.61, 0, color=F, zorder=-2)
        for v in [0, 1]:
            u.axvline(v, color=G, lw=0.55, ls="--")
        vv = []
        for ss in ["direct", "quality90"]:
            dd = tab("D_" + dom + "_" + ss).groupby("trait").mean(numeric_only=True)
            vv.append(
                ((dd.observed - dd.Brownian) / (dd.permuted - dd.Brownian))
                .reindex(keys)
                .values
            )
        for i, pair in enumerate(np.array(vv).T):
            if np.isnan(pair).all():
                label(u, 0.35, i, "–", G, 7)
            else:
                u.plot(pair, [i, i], c=G)
                for k in [1, 0]:
                    if np.isfinite(pair[k]):
                        mark(
                            u,
                            pair[k],
                            i,
                            [C, "#775D9D"][j],
                            13 if not k else 37,
                            "o",
                            not k,
                        )
    finish("S4_source")


main3()
clustering()


def affinity():
    """Compose the masked domain tree and plot patristic distances and host breadth."""
    global fig, H, clips
    H = 462
    fig = plt.figure(figsize=(W / 72, H / 72))
    clips = []
    panel(9, 11, "a", "Phylogeny with three aligned positions masked")
    crop(12, (36, 86, 300, 335), 7, 20, 246)
    panel(265, 11, "b", "Distances to α-CA and η-CA references")
    df = tab("masked_distances")
    delta = (df.eta_distance - df.alpha_distance).to_numpy()
    assert np.isfinite(delta).all()
    txt(270, 42, "Closer to η-CA", 7, O, True)
    txt(498, 42, "Closer to α-CA", 7, C, True, "right")
    txt(270, 55, f"{(delta < 0).sum()} of {len(delta)} domains", 7, G)
    txt(498, 55, f"{(delta > 0).sum()} of {len(delta)} domains", 7, G, False, "right")
    a = box(270, 65, 220, 145)
    grid = np.linspace(delta.min(), delta.max(), 256)
    density = gaussian_kde(delta)(grid)
    a.axvspan(-0.5, 0, color=R)
    a.axvline(0, ls="--", lw=0.7, color=O)
    a.fill_between(grid, 0, density / density.max(), color="#c3e2dd")
    a.plot(grid, density / density.max(), color=C, lw=0.9)
    lo, mid, hi = np.quantile(delta, [0.25, 0.5, 0.75])
    a.plot([lo, hi], [-0.18] * 2, color=N, lw=2.8, solid_capstyle="round")
    a.scatter(mid, -0.18, s=22, fc="white", ec=N, lw=0.8, zorder=4)
    # Keep the measured distance on the horizontal axis. Stack nearly coincident dots.
    placed = []
    for v in sorted(delta):
        for j in range(len(delta)):
            y = (1 if j % 2 == 0 else -1) * ((j + 1) // 2) * 0.048
            if all(
                ((v - x0) / 0.037) ** 2 + ((y - y0) / 0.046) ** 2 >= 1
                for x0, y0 in placed
            ):
                break
        placed.append((v, y))
    xy = np.array(placed)
    a.scatter(xy[:, 0], xy[:, 1] - 0.94, s=3.8, c=C, lw=0)
    a.set(
        xlim=(-0.5, 3.1),
        ylim=(-1.72, 1.15),
        xticks=[-0.5, 0, 1, 2, 3],
        yticks=[],
        xlabel="Distance to η-CA minus distance to α-CA\n(substitutions per site)",
    )
    txt(
        383,
        252,
        f"Median  {mid:+.2f}      Range  {delta.min():+.2f} to {delta.max():+.2f}",
        7,
        N,
        True,
        "center",
    )
    panel(134, 290, "c", "Number of phyla per terminal group")
    key(150, 310, "Four alternative trees", C)
    key(256, 310, "Fewer than four", O)
    a = box(165, 326, 208, 99)
    a.set_xscale("log")
    a.set(
        xlim=(0.85, 9500),
        ylim=(-0.5, 26),
        yticks=[1, 5, 10, 15, 20, 25],
        xlabel="GTDB MAGs per group (log scale)",
    )
    a.set_xticks([1, 10, 100, 1000, 5000], ["1", "10", "100", "1,000", "5,000"])
    a.grid(True)
    counts = (
        gt.assign(consistent=gt.recovered == 4)
        .groupby(["GTDB_genomes", "GTDB_phyla", "consistent"])
        .size()
    )
    for (x, y, stable), count in counts.sort_values(ascending=False).items():
        a.scatter(
            x,
            y,
            s=8 * count if y == 1 else 10,
            color=C if stable else O,
            lw=0,
            clip_on=False,
        )
    for tag, offset in [("CAS2", (-26, 4)), ("CcaA", (26, 7))]:
        r = gt[gt.reference_names == tag].iloc[0]
        a.annotate(
            tag,
            (r.GTDB_genomes, r.GTDB_phyla),
            offset,
            textcoords="offset points",
            fontsize=7,
            weight="bold",
            arrowprops={"arrowstyle": "-", "lw": 0.45, "color": N},
        )
    finish("S5")


affinity()
