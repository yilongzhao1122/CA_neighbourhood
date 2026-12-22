"""Expected PC richness and exact habitat intersections under sampling without replacement."""

from itertools import product
from io import BytesIO
import fitz
import numpy as np
import pandas as pd
from scipy.special import gammaln
import matplotlib.pyplot as plt
from matplotlib.ticker import StrMethodFormatter

colours = ["#2765a2", "#00aeb8", "#b97a31", "#a64e9e"]
ink = "#203953"


def occurrence(total, carriers, depth):
    """Probability of observing each cluster. Evaluate the hypergeometric zero term in log space."""
    k, inv = np.unique(np.asarray(carriers, dtype=int), return_inverse=True)
    depth = np.atleast_1d(depth).astype(int)
    if min(k) < 0 or max(k) > total or min(depth) < 0 or max(depth) > total:
        raise ValueError("Inconsistent sample and population counts")
    n = depth[:, None]
    left = total - k - n
    logzero = (
        gammaln(total - k + 1)
        + gammaln(total - n + 1)
        - gammaln(total + 1)
        - gammaln(np.maximum(0, left) + 1)
    )
    p = np.where(left < 0, 1.0, -np.expm1(np.minimum(0, logzero)))
    p[:, k == 0] = 0
    p[depth == 0] = 0
    return p[:, inv]


def intersections(p):
    """Columns are habitats. The empty cell is excluded from the sampled union."""
    cells = []
    for mask in product([True, False], repeat=p.shape[1]):
        if any(mask):
            value = np.prod(np.where(mask, p, 1 - p), axis=1).sum()
            cells.append((mask, value))
    cells.sort(key=lambda cell: -cell[1])
    patterns, counts = map(np.array, zip(*cells))
    np.testing.assert_allclose(counts @ patterns, p.sum(0), atol=1e-6)
    return patterns, counts


def draw(doc, out, hab, sizes, total):
    data = pd.read_csv("data/MAG_counts_by_PC.csv")
    assert data.PC.is_unique
    h = data[hab].to_numpy()
    whole = h.sum(1) + data.Unclassified.values
    observed = (h > 0).astype(float)
    depth = min(sizes)
    x = np.linspace(0, depth, 120, dtype=int)
    curves = [occurrence(n, k, x) for n, k in zip(sizes, h.T)]
    expected = np.array([c[-1] for c in curves]).T
    check = (
        pd.read_csv("data/Habitat.csv")
        .query('group=="Any"')
        .set_index("habitat")
        .loc[hab]
    )
    np.testing.assert_allclose(
        expected.sum(0), check.expected_PCs_21358_MAGs, atol=0.0001
    )
    plt.rcParams.update(
        {
            "font.family": "Liberation Sans",
            "font.size": 6.4,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.linewidth": 0.5,
            "xtick.major.width": 0.45,
            "ytick.major.width": 0.45,
            "xtick.major.size": 2,
            "ytick.major.size": 2,
            "xtick.major.pad": 2,
            "ytick.major.pad": 2,
            "pdf.fonttype": 42,
        }
    )
    W = doc[0].rect.width
    H = 182

    def canvas():
        return plt.figure(figsize=(W / 72, H / 72))

    def axes(x, y, w, h):
        return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])

    def text(x, y, t, size=6.4, b=False, c=ink, ha="left"):
        fig.text(
            x / W,
            1 - y / H,
            t,
            fontsize=size,
            ha=ha,
            va="center",
            weight="bold" if b else "normal",
            color=c,
        )

    def pdf():
        buf = BytesIO()
        fig.savefig(buf, format="pdf")
        plt.close(fig)
        return fitz.open(stream=buf.getvalue(), filetype="pdf")

    def upset(offset, p, expected=False):
        m, v = intersections(p)
        bars = axes(offset + 99, 35, 174, 72)
        bars.bar(
            range(len(v)),
            v,
            color=[colours[np.argmax(r)] if sum(r) == 1 else "#414955" for r in m],
            width=0.65,
        )
        bars.set(
            xlim=(-0.6, len(v) - 0.4),
            ylim=(0, v.max() * 1.16),
            xticks=[],
            ylabel="Expected number of PCs" if expected else "Intersection size",
        )
        for j, z in enumerate(v):
            bars.text(j, z + v.max() * 0.042, f"{z:.0f}", fontsize=5.8, ha="center")
        dots = axes(offset + 99, 107, 174, 49)
        dots.set(xlim=bars.get_xlim(), ylim=(3.5, -0.5))
        dots.axis("off")
        marginal = axes(offset + 9, 107, 45, 49)
        marginal.barh(range(4), p.sum(0), color=colours, height=0.5)
        marginal.set(
            ylim=(3.5, -0.5),
            yticks=[],
            xlabel="Expected clusters" if expected else "Protein clusters",
        )
        marginal.invert_xaxis()
        marginal.spines["left"].set_visible(False)
        marginal.xaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
        for i, name in enumerate(hab):
            if i % 2 == 0:
                dots.axhspan(i - 0.5, i + 0.5, color="#f4f5f5", lw=0)
            text(offset + 95, 107 + (i + 0.5) * 49 / 4, name, 6.05, ha="right")
        for j, r in enumerate(m):
            ids = np.flatnonzero(r)
            dots.plot([j] * 2, [ids[0], ids[-1]], color="#343d4b", lw=0.65)
            dots.scatter(
                [j] * 4,
                range(4),
                s=3.8,
                c=[colours[i] if z else "#dedede" for i, z in enumerate(r)],
                lw=0,
                zorder=3,
            )
        print("PC union and shared richness", v.sum(), v[m.sum(1) > 1].sum())
        return v.sum()

    fig = canvas()
    union = upset(1, observed)
    text(
        5,
        10,
        f"c   Observed overlap of {union:,.0f} PCs across four habitats",
        8.6,
        True,
    )
    text(
        271,
        23,
        f"{len(data) - union:,.0f} additional PCs occurred only in unclassified MAGs",
        6,
        ha="right",
    )
    text(289, 10, f"d   PC accumulation across {total:,} MAGs", 8.6, True)
    fractions = np.array([0.25, 1 / 3, 0.5, 0.75, 1])
    ns = np.rint(total * fractions).astype(int)
    N = np.unique(np.r_[np.linspace(0, total, 200, dtype=int), ns])
    A = occurrence(total, whole, N)
    allpc = A.sum(1)
    multi = A[:, whole > 1].sum(1)
    a = axes(326, 34, 144, 119)
    a.plot(N, allpc, c="black", lw=1.1)
    a.plot(N, multi, c="#999999", lw=1)
    a.set(
        xlim=(0, total),
        ylim=(0, allpc.max() * 1.08),
        ylabel="Number of protein clusters",
        xlabel="Number of MAGs sampled",
    )
    a.set_xticks(
        np.linspace(0, total, 5),
        [f"{i:,.0f}" for i in np.linspace(0, total, 5)],
        fontsize=5.55,
    )
    a.yaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
    t = a.twiny()
    t.set_xlim(a.get_xlim())
    t.spines["top"].set_visible(True)
    t.set_xticks(ns, ["1/4", "1/3", "1/2", "3/4", "All"], fontsize=5.6)
    for j, k in enumerate(np.searchsorted(N, ns)):
        a.plot([N[k]] * 2, [multi[k], allpc[k]], c="#cf303f", lw=0.55)
        a.annotate(
            f"{100 * (1 - multi[k] / allpc[k]):.2f}%",
            (N[k], (multi[k] + allpc[k]) / 2),
            xytext=[(-2, 6), (0, -10), (0, 0), (0, 0), (-4, 1)][j],
            textcoords="offset points",
            color="#c93137",
            fontsize=5.7,
            ha="right" if j in [0, 4] else "center",
            bbox=dict(facecolor="white", lw=0, pad=0.2),
        )
    a.text(0.2, 0.88, "All candidate PCs", transform=a.transAxes)
    a.text(
        0.65,
        0.29,
        "Detected in ≥2 MAGs\nin the full catalogue",
        transform=a.transAxes,
        ha="center",
    )
    layer = pdf()
    result = fitz.open()
    page = result.new_page(width=W, height=232 + H + 352)
    for y0, y1, source in [(0, 232, 0), (232 + H, 232 + H + 352, 400)]:
        page.show_pdf_page(
            fitz.Rect(0, y0, W, y1),
            doc,
            0,
            clip=fitz.Rect(0, source, W, source + y1 - y0),
        )
    page.show_pdf_page(fitz.Rect(0, 232, W, 232 + H), layer, 0)
    result.save(out / "Figure2.pdf", garbage=4, deflate=True)
    fig = canvas()
    text(6, 10, "a    Expected PC richness by habitat", 8.25, True)
    text(
        212,
        10,
        f"b    Expected PC intersections at {depth:,} MAGs per habitat",
        8.25,
        True,
    )
    a = axes(45, 33, 150, 123)
    for q, c, name in zip(curves, colours, hab):
        a.plot(
            x,
            q.sum(1),
            color=c,
            label=name,
            lw=1.15,
            ls="--" if name == "Engineered" else "-",
        )
    a.set(
        xlim=(0, depth),
        ylim=(0, 1000),
        xlabel="MAGs sampled per habitat",
        ylabel="Expected number of PCs",
    )
    a.set_xticks([0, 5000, 10000, 15000, depth])
    a.xaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
    a.yaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
    a.legend(
        frameon=False,
        fontsize=5.9,
        loc="lower right",
        ncol=2,
        columnspacing=0.8,
        handlelength=1.4,
    )
    union = upset(224, expected, True)
    text(498, 22, f"Expected union = {union:,.1f} PCs", 6.5, ha="right")
    pdf().save(out / "S3.pdf", garbage=4, deflate=True)
