"""All-record views of CDS counts. No subsampling and no winsorization."""

from pathlib import Path
import os, json
import numpy as np
import pandas as pd
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.font_manager import fontManager
from matplotlib.ticker import NullLocator
from scipy.ndimage import gaussian_filter1d
import fitz

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
OUT = ROOT / "plots"
QA = ROOT / "checks"
T = ROOT / "source_data"
for p in (OUT, QA, T):
    p.mkdir(exist_ok=True)
for f in DATA.glob("*.ttf"):
    fontManager.addfont(str(f))
mpl.rcParams.update(
    {
        "font.family": "Liberation Sans",
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "svg.hashsalt": "S1eFull",
        "font.size": 7,
        "axes.linewidth": 0.55,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "text.color": "#1D2228",
        "xtick.labelsize": 6.35,
        "ytick.labelsize": 6.35,
        "xtick.major.pad": 2.2,
        "axes.edgecolor": "#38414A",
        "xtick.major.size": 2.4,
        "xtick.major.width": 0.5,
        "axes.unicode_minus": False,
        "axes.labelsize": 6.85,
    }
)
colors = pd.read_csv(DATA / "habitat_colours.csv").set_index("group").colour.to_dict()
df = pd.read_csv(DATA / "assemblies.csv.gz")
assert set(df.habitat4) == set(colors)
groups = {k: df.loc[df.habitat4 == k, "CDS"].to_numpy() for k in colors}
totals = [
    df.CDS.sum(),
    df.loc[df.representative_main70_5, "CDS"].sum(),
    df.loc[df.representative_sensitivity90_5, "CDS"].sum(),
]
pd.DataFrame(
    {
        "catalogue": ["Full", "70/5 representatives", "90/5 representatives"],
        "CDS": totals,
    }
).to_csv(T / "S1f.csv", index=False)
threshold = 10000
stats = []
curves = {}
qr = {}
x = np.arange(0, threshold + 1, 10)
for name, v in groups.items():
    q1, med, q3 = np.quantile(v, [0.25, 0.50, 0.75])
    qr[name] = [q1, med, q3]
    stats.append(
        [
            name,
            len(v),
            v.min(),
            q1,
            med,
            q3,
            v.max(),
            (v <= threshold).sum(),
            (v > threshold).sum(),
        ]
    )
    # Evaluate the Gaussian KDE on the integer CDS support with reflection at zero.
    # The probability mass is normalized over ALL observations, including the tail.
    mass = np.bincount(v, minlength=threshold + 1) / len(v)
    curves[name] = gaussian_filter1d(mass, 150.0, mode="reflect", truncate=5)[x]
peak = max(c.max() for c in curves.values())
stats = pd.DataFrame(
    stats,
    columns=[
        "group",
        "n",
        "min",
        "Q1",
        "median",
        "Q3",
        "max",
        "at_most_10000",
        "over_10000",
    ],
)
stats.to_csv(T / "S1e.csv", index=False)
pd.DataFrame({"CDS": x, **curves}).to_csv(T / "S1e_density.csv", index=False)
df[df.CDS > threshold].sort_values(["habitat4", "CDS"])[
    ["mag_key", "habitat4", "CDS"]
].to_csv(T / "S1e_tail.csv", index=False)


def mix(c, amt):
    return 1 - amt * (1 - np.asarray(to_rgb(c)))


def stack(vals, width, height):
    # Stack close tail dots vertically, preserving the data coordinate.
    xs = np.log10(vals / threshold) / np.log10(12.5) * width
    for diameter in np.arange(0.64, 0.12, -0.02):
        pos = []
        for i, u in enumerate(xs):
            for offset in np.arange(0, height * 0.42, diameter * 0.53):
                for o in (offset, -offset):
                    if all(
                        (u - z) ** 2 + (o - v) ** 2 >= (diameter * 1.02) ** 2
                        for z, v in pos
                    ):
                        pos.append((u, o))
                        break
                else:
                    continue
                break
            else:
                break
        if len(pos) == len(xs):
            return np.array(pos)[:, 1] / height
    raise RuntimeError("Tail stack failed")


def panel(mode):
    rng = np.random.default_rng(216744)
    W, H = 183.0, 67.0
    fig = plt.figure(figsize=(W / 25.4, H / 25.4), dpi=160, facecolor="white")
    top, ht = 13.4, 43.8

    def axis(left, width):
        a = fig.add_axes((left / W, (H - top - ht) / H, width / W, ht / H))
        a.set_ylim(4.5, -0.5)
        a.set_yticks([])
        return a

    def txt(X, Y, s, size=6.6, b=False, align="left", color="#171F26"):
        fig.text(
            X / W,
            1 - Y / H,
            s,
            fontsize=size,
            weight="bold" if b else "normal",
            ha=align,
            va="center",
            color=color,
        )

    txt(1.1, 3.6, "e", 10.4, True)
    txt(7.6, 3.6, "Predicted coding sequences by habitat", 7.7)
    txt(106.7, 3.6, "f", 10.4, True)
    txt(113.2, 3.6, "Total predicted coding sequences", 7.7)
    txt(1.1, 9.85, "Habitat", 6.5, True)
    txt(27.3, 9.85, "Median", 6.5, True, "right")
    txt(
        52.7,
        9.85,
        f"≤10,000 CDSs  (n = {stats.at_most_10000.sum():,})",
        6.4,
        False,
        "center",
    )
    txt(89.7, 9.85, ">10,000 CDSs", 6.4, False, "center")
    txt(103.4, 9.85, "n", 6.4, True, "right")
    a = axis(30.1, 45.2)
    t = axis(79.8, 18.7)
    b = axis(131.5, 50.2)
    a.set_xlim(0, 10000)
    a.set_xticks([0, 2500, 5000, 7500, 10000], ["0", "2.5k", "5k", "7.5k", "10k"])
    a.set_xlabel("CDSs per assembly", labelpad=2.3)
    t.set_xscale("log")
    t.set_xlim(9500, 125000)
    t.xaxis.set_minor_locator(NullLocator())
    t.set_xticks([10000, 30000, 100000], ["10k", "30k", "100k"])
    t.set_xlabel("CDSs (log scale)", labelpad=2.3)
    npoints = 0
    for i, (g, v) in enumerate(groups.items()):
        c = colors[g]
        q1, med, q3 = qr[g]
        txt(1.1, top + ht * (i + 0.5) / 5, g, 6.35)
        txt(27.3, top + ht * (i + 0.5) / 5, f"{med:,.0f}", 6.45, True, "right")
        ly = curves[g] / peak
        inner = v[v <= threshold]
        out = np.sort(v[v > threshold])
        npoints += len(out) + len(inner)
        if i < 4:
            for ax in [a, t]:
                ax.axhline(i + 0.5, color="#e7eaee", linewidth=0.4, zorder=-3)
        if mode == "Ridge":
            base = i + 0.36
            yy = base - 0.795 * ly
            a.fill_between(x, base, yy, facecolor=mix(c, 0.36), linewidth=0)
            use = np.r_[q1, x[(x > q1) & (x < q3)], q3]
            a.fill_between(
                use, base, np.interp(use, x, yy), facecolor=mix(c, 0.92), linewidth=0
            )
            a.plot(x, yy, color=mix(c, 1.08).clip(0, 1), linewidth=0.76)
            a.plot(
                [med, med],
                [base, np.interp(med, x, yy)],
                color="#1E2B39",
                lw=1.02,
                solid_capstyle="butt",
            )
        elif mode == "Violin":
            half = ly * 0.44
            a.fill_between(
                x, i - half, i + half, facecolor=mix(c, 0.62), lw=0.56, edgecolor=c
            )
            for q in [q1, med, q3]:
                dh = np.interp(q, x, half)
                a.plot(
                    [q, q],
                    [i - dh, i + dh],
                    color="#122A38",
                    lw=0.93 if q == med else 0.69,
                    linestyle=(0, (2, 1)) if q == med else (0, (1, 1)),
                )
        else:
            a.scatter(
                inner,
                i + rng.uniform(-0.36, 0.36, len(inner)),
                s=0.45,
                c=c,
                alpha=0.072,
                edgecolors="none",
                rasterized=True,
            )
            a.plot([med, med], [i - 0.4, i + 0.4], color="#1E2B39", lw=1.02)
        offsets = stack(out, 18.7 * np.log(12.5) / np.log(125 / 9.5), ht / 5)
        t.scatter(
            out,
            i + offsets,
            s=(0.64 * 72 / 25.4) ** 2,
            color=c,
            alpha=0.84,
            edgecolors="none",
            clip_on=False,
        )
        txt(103.4, top + ht * (i + 0.5) / 5, str(len(out)), 6.4, False, "right")
    assert npoints == len(df)
    b.set_ylim(2.57, -0.57)
    b.set_xlim(0, 915)
    b.spines["left"].set_visible(True)
    b.set_xticks([0, 200, 400, 600])
    b.spines["bottom"].set_bounds(0, 640)
    b.set_yticks(
        [0, 1, 2],
        ["Full catalogue", "70/5\nrepresentatives", "90/5\nrepresentatives"],
        fontsize=6.6,
    )
    b.tick_params(axis="y", length=0, pad=3.6)
    b.set_xlabel("Predicted CDSs (millions)", labelpad=2.3)
    b.barh(
        [0, 1, 2],
        np.array(totals) / 1e6,
        height=0.57,
        color=["#8E9EAC", "#2C6195", "#187F80"],
        edgecolor="none",
    )
    for i, v in enumerate(totals):
        b.text(v / 1e6 + 18, i, f"{v:,}", va="center", ha="left", fontsize=6.4)
    fig.canvas.draw()
    assert (
        np.ptp(
            np.array([ax.get_position().bounds for ax in [a, t, b]])[:, [1, 3]], axis=0
        ).max()
        < 1e-7
    )
    if os.environ.get("FIGURE_QA"):
        from audit_panel_alignment import require_matplotlib_panel_alignment

        require_matplotlib_panel_alignment(
            fig,
            axes=[a, t, b],
            panel_ids=["body", "tail", "f"],
            row_groups=[["body", "tail"], ["tail", "f"]],
            json_out=QA / (mode + "_alignment.json"),
        )
    base = OUT / ("BiomeMAG_S1ef_" + mode)
    for ext in ["pdf", "svg", "png", "tiff"] if mode == "Ridge" else ["pdf", "svg"]:
        args = (
            {"metadata": {"Date": None}}
            if ext == "svg"
            else {"metadata": {"CreationDate": None}}
            if ext == "pdf"
            else {"pil_kwargs": {"compression": "tiff_lzw"}}
            if ext == "tiff"
            else {}
        )
        fig.savefig(base.with_suffix("." + ext), dpi=600, facecolor="white", **args)
    plt.close(fig)
    with fitz.open(base.with_suffix(".pdf")) as doc:
        doc[0].get_pixmap(matrix=fitz.Matrix(2.6, 2.6)).save(QA / (mode + ".png"))


if __name__ == "__main__":
    for mode in ["Ridge", "Violin", "AllPoints"]:
        panel(mode)
