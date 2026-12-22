"""Rebuild the two revised vector panels and verify the section 1 summaries."""

import re
from pathlib import Path
import numpy as np
import pandas as pd
import fitz
from scipy.ndimage import gaussian_filter1d
import matplotlib as mpl

mpl.use("Agg")
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from matplotlib import pyplot as plt
from matplotlib.font_manager import fontManager
from matplotlib.patches import Rectangle

root = Path(__file__).resolve().parent
src = root / "source"
out = root / "out"
out.mkdir(exist_ok=True)
for f in src.glob("*.ttf"):
    fontManager.addfont(str(f))
mpl.rcParams.update(
    {"font.family": "Liberation Sans", "pdf.fonttype": 42, "pdf.use14corefonts": False}
)


def read(name):
    return pd.read_csv(
        src / name, low_memory=False, sep="\t" if ".tsv" in name else ","
    )


def export(frame, name):
    frame.to_csv(out / name, index=False, float_format="%.9g")


cat = read("catalogue.tsv.gz")
cds = read("CDS_environment.tsv.gz")
x = cat.merge(cds, on=["mag_key", "genome_id"], validate="1:1").rename(
    columns={"total_predicted_proteins": "CDS"}
)
assert len(x) == len(cat) == len(cds) and x.mag_key.is_unique
assert (x.CDS > 0).all() and (x.contigs > 0).all()
grid = read("a_habitat.csv")
assert grid.genomes.sum() == x.mapped.sum()
colours = read("habitat_colours.csv").set_index("group").colour.to_dict()
totals = []
summary = []
for tag, limit, rep in [
    ("70/5", 70, "representative_main70_5"),
    ("90/5", 90, "representative_sensitivity90_5"),
]:
    mask = x.completeness.ge(limit) & x.contamination.le(5)
    assert mask.equals(x[f"quality_{limit}_5"]) and not (x[rep] & ~mask).any()
    q = x[mask]
    r = x[x[rep]]
    totals.append(
        [
            tag,
            len(q),
            len(r),
            q.CDS.sum(),
            r.CDS.sum(),
            100 * r.CDS.sum() / q.CDS.sum(),
            100 * r.CDS.sum() / x.CDS.sum(),
        ]
    )
    for h in colours:
        counts = [t[t.habitat4.eq(h)].CDS for t in (x, q, r)]
        a, b, c = counts
        summary.append(
            [
                tag,
                h,
                len(a),
                len(b),
                len(c),
                100 * len(c) / len(b),
                a.median(),
                b.median(),
                c.median(),
                100 * (c.median() / b.median() - 1),
            ]
        )
assert q.mag_key.is_unique
totals = pd.DataFrame(
    totals,
    columns="threshold all_passing_MAGs representative_MAGs all_passing_CDS representative_CDS pct_CDS_within_threshold pct_CDS_full_catalogue".split(),
)
print(totals.to_string(index=False))
export(totals, "CDS_totals.csv")
s = pd.DataFrame(
    summary,
    columns="threshold habitat catalogue_MAGs passing_MAGs representative_MAGs selection_pct median_catalogue median_passing median_representatives percent_change".split(),
)
export(s, "CDS_by_habitat.csv")
for _, b in s.query("habitat!='Unclassified'").groupby("threshold"):
    for k in ["median_catalogue", "median_passing", "median_representatives"]:
        assert list(b.sort_values(k, ascending=False).habitat) == [
            "Soil",
            "Engineered",
            "Marine",
            "Inland water",
        ]
rna = read("MAG_90_5_call_bounds.tsv.gz")
assert len(rna) == len(q) and rna.mag_key.is_unique
v = q.merge(rna, on=["mag_key", "genome_id", "habitat4"], validate="1:1")
assert len(v) == len(q) and (v.n50 == v.N50).all()
assert (
    pd.qcut(v.N50, 4, labels=["Q1", "Q2", "Q3", "Q4"]).astype(str) == v.n50_all_quartile
).all()
held = v.result_source.eq("existing_identity_hold")
assert held.sum() == 1
for key in ["5S", "16S", "23S", "All"]:
    v[key] = v[key + "_upper"].where(~held, 0)
print(v[["5S", "16S", "23S", "All"]].sum(), 100 * v[["5S", "16S", "23S", "All"]].mean())
export(
    pd.DataFrame(
        [
            [k, len(v), v[k].sum(), 100 * v[k].mean(), v[k + "_lower"].sum()]
            for k in ["5S", "16S", "23S", "All"]
        ],
        columns=[
            "marker",
            "denominator",
            "positive",
            "pct",
            "concordance_rule_positive",
        ],
    ),
    "rRNA_markers.csv",
)
joint = []
for name in ["Pooled", *colours]:
    g = v if name == "Pooled" else v[v.habitat4 == name]
    for qt, j in g.groupby("n50_all_quartile"):
        joint.append(
            [name, qt, len(j), j.All.sum(), 100 * j.All.mean(), j.All_lower.sum()]
        )
joint = pd.DataFrame(
    joint,
    columns="group quartile records positive percent concordance_rule_positive".split(),
)
export(joint, "rRNA_quartiles.csv")
points = read("Fig1d_points.csv")
boxes = read("Fig1d_boxes.csv")
assert len(points) == points.mag_key.nunique() == 200
a = x.set_index("mag_key").loc[points.mag_key]
assert (a.habitat4.values == points.group.values).all()
keys = list(boxes.key)
np.testing.assert_allclose(a[keys], points[keys])
limits = [(47, 103), (-0.6, 10.6), (0.23, 15000), (0.61, 23000)]
# Gaussian smoothing on the displayed scale with reflection at the observed boundaries.
# Smooth a finely binned empirical distribution to avoid an n x grid memory allocation.
dens = []
for i, row in enumerate(boxes.itertuples()):
    raw = x[row.key].to_numpy() / row.divisor
    assert np.isfinite(raw).sum() == row.n == len(cat)
    np.testing.assert_allclose(
        np.quantile(raw, [0, 0.25, 0.5, 0.75, 1]),
        [row.minimum, row.q1, row.median, row.q3, row.maximum],
    )
    z = np.log10(raw) if i >= 2 else raw
    bandwidth = [0.85, 0.17, 0.052, 0.052][i]
    hist, edges = np.histogram(z, bins=2048)
    assert hist.sum() == len(cat)
    dx = edges[1] - edges[0]
    smooth = gaussian_filter1d(
        hist.astype(float), bandwidth / dx, mode="reflect", truncate=5
    )
    t = np.linspace(edges[0], edges[-1], 401)
    density = np.interp(t, (edges[1:] + edges[:-1]) / 2, smooth) / (dx * len(z))
    dens.append(
        pd.DataFrame(
            dict(
                metric=row.key,
                value=10**t if i >= 2 else t,
                scale=row.scale,
                bandwidth=bandwidth,
                density=density,
                relative_width=density / density.max(),
            )
        )
    )
export(pd.concat(dens), "Fig1d_density.csv")


def main_plot(show_points):
    doc = fitz.open(src / "Fig1_original.pdf")
    ids = [
        item[0]
        for item in doc[0].get_xobjects()
        if item[1] == "Fm1" and abs(item[3][2] - 316.063) < 0.02
    ]
    ref = next(i for i in ids if doc.xref_stream(i).count(b" Do") == 800)
    b = doc.xref_stream(ref).decode("latin1")
    # The original Matplotlib stream has one contiguous series of box, whisker,
    # axis, marker and median commands per metric. All other artwork is retained.
    pattern = r"q 1 G ([0-9.]+) 28.204726 31.46457 87.732288 re W n 0 G 1 J 1 j .62 w .*?\.95 w [0-9.]+ [0-9.]+ m [0-9.]+ [0-9.]+ l S Q"
    parts = list(re.finditer(pattern, b))
    assert len(parts) == 4
    for i in reversed(range(4)):
        m = parts[i]
        base = float(m.group(1))
        row = boxes.iloc[i]
        lo, hi = limits[i]
        if i >= 2:
            lo, hi = np.log10([lo, hi])

        def Y(val):
            z = np.log10(val) if i >= 2 else val
            return 28.204726 + 87.732288 * (z - lo) / (hi - lo)

        # Check that the 200 original marker positions also match the source data.
        moves = np.array(re.findall(r"1 0 0 1 ([-0-9.]+) ([-0-9.]+) cm", m[0]), float)
        assert moves.shape == (200, 2)
        obs = np.cumsum(moves, axis=0)
        np.testing.assert_allclose(
            obs[:, 1], Y(points[row.key].values / row.divisor), atol=0.002
        )
        np.testing.assert_allclose(
            obs[:, 0], base + 31.46457 * (0.5 + points.jitter.values / 1.32), atol=0.002
        )
        ctr = base + (9.45 if show_points else 8.0)
        w = 5.55 if show_points else 4.15
        left = base + (17.65 if show_points else 15.3)
        path = ["q 1 J 1 j .13 .22 .30 RG"]

        def line(x1, y1, x2, y2, lw):
            path.append(f"{lw} w {x1:.4f} {y1:.4f} m {x2:.4f} {y2:.4f} l S")

        line(base, 28.204726, base, 115.93701, 0.53)
        bottom, lq, med, uq, top = [
            Y(row[k]) for k in ["minimum", "q1", "median", "q3", "maximum"]
        ]
        for end, border in [(bottom, lq), (top, uq)]:
            line(ctr, end, ctr, border, 0.56)
            line(ctr - w * 0.63, end, ctr + w * 0.63, end, 0.56)
        path.append(
            f".92 .95 .98 rg .61 w {ctr - w:.4f} {lq:.4f} {2 * w:.4f} {uq - lq:.4f} re B"
        )
        if show_points:
            path.append("q /A3 gs 1 G .065 w")
            for r in points.itertuples():
                px = ctr + 13.6 * r.jitter
                py = Y(getattr(r, row.key) / row.divisor)
                rgb = " ".join(f"{c:.5f}" for c in to_rgb(colours[r.group]))
                path.append(f"q {rgb} rg .686 0 0 .686 {px:.4f} {py:.4f} cm /Fm1 Do Q")
            path.append("Q")
        line(ctr - w, med, ctr + w, med, 1)
        right = base + 31.6
        arr = dens[i]
        xx = left + arr.relative_width.to_numpy() * (right - left)
        yy = Y(arr.value.to_numpy())
        path.append(f".66 .80 .89 rg .19 .39 .55 RG .48 w {left:.4f} {bottom:.4f} m")
        path.extend(f"{u:.4f} {v:.4f} l" for u, v in zip(xx, yy))
        path.append(f"{left:.4f} {top:.4f} l h B Q")
        b = b[: m.start()] + " ".join(path) + b[m.end() :]
    doc.update_stream(ref, b.encode("latin1"))
    stem = "Figure1_with_points" if show_points else "BiomeMAG_Figure1"
    doc.save(out / (stem + ".pdf"), garbage=4, deflate=True)
    if not show_points:
        sub = fitz.open(out / (stem + ".pdf"))
        sub.new_page(width=316.063, height=143.14962)
        page = sub[1]
        idx = next(
            t[0]
            for t in sub[0].get_xobjects()
            if t[1] == "Fm1"
            and abs(t[3][2] - 316.063) < 0.02
            and b"28.204726" in sub.xref_stream(t[0])
        )
        sub.xref_set_key(
            page.xref, "Resources", f"<< /XObject << /Quality {idx} 0 R >> >>"
        )
        stream = sub.get_new_xref()
        sub.update_object(stream, "<<>>")
        sub.update_stream(stream, b"q /Quality Do Q")
        page.set_contents(stream)
        sub.delete_page(0)
        sub.save(out / "BiomeMAG_Fig1d.pdf", garbage=4, deflate=True)


for flag in [False, True]:
    main_plot(flag)


def supplementary():
    from io import BytesIO

    original = fitz.open(src / "FigS1_original.pdf")
    W = original[0].rect.width
    H = 217.70079
    fig = plt.figure(figsize=(W / 72, H / 72))
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, W), ylim=(H, 0))
    ax.axis("off")
    ink = "#163149"
    mute = "#3A5871"

    def text(x, y, s, sz=6.6, bold=False, align="left", colour=ink):
        ax.text(
            x,
            y,
            s,
            va="center",
            ha=align,
            fontsize=sz,
            fontweight="bold" if bold else "normal",
            color=colour,
        )

    def rect(x, y, w, h, c):
        ax.add_patch(Rectangle((x, y), w, h, facecolor=c, lw=0))

    text(3.543, 9.45, "b", 10.5, True, colour="black")
    text(
        21.827,
        9.45,
        "Joint detection of 5S, 16S and 23S rRNA genes",
        8.1,
        colour="#161616",
    )
    text(W - 5.67, 9.8, "90/5 set", 6.6, align="right", colour=mute)
    text(5.67, 35.2, "Pooled", 6.95, True)
    text(5.67, 45.4, f"n = {len(v):,}", colour=mute)
    text(5.67, 63.5, "Contig N50", 6.95, True)
    text(5.67, 72.9, "(bp)", 6.45, colour=mute)
    xx = 88.7 + np.arange(4) * 106.343 + 52.66
    pooled = joint[joint.group == "Pooled"].percent.values
    yy = 59.2 - 0.677 * pooled
    ax.plot(xx, yy, lw=1.05, marker="o", ms=3.4, color="#224F55")
    cuts = np.floor(v.N50.quantile([0.25, 0.5, 0.75])).astype(int).to_numpy()
    bounds = [
        f"≤{cuts[0]:,}",
        f"{cuts[0] + 1:,}–{cuts[1]:,}",
        f"{cuts[1] + 1:,}–{cuts[2]:,}",
        f"≥{cuts[2] + 1:,}",
    ]
    for j, (name, cut) in enumerate(
        zip(["First", "Second", "Third", "Fourth"], bounds)
    ):
        text(xx[j], yy[j] - 8.4, f"{pooled[j]:.1f}%", 6.88, True, "center")
        text(xx[j], 63.5, name + " quartile", 6.95, True, "center")
        text(xx[j], 73, cut, 6.45, False, "center", mute)
    cm = LinearSegmentedColormap.from_list(
        "teal",
        ["#F0F6F6", "#CDEAE4", "#ACE0D4", "#72BFB2", "#2B7277", "#175F68"],
        N=256,
    )
    for i, (hab, col) in enumerate(colours.items()):
        top = 80.08 + 22.989 * i
        rect(4.535, top, 83.16, 22, 0.88 + 0.12 * np.array(to_rgb(col)))
        rect(4.535, top, 3.43, 22, col)
        text(10.94, top + 11, hab)
        for j, row in enumerate(joint[joint.group == hab].itertuples()):
            rect(xx[j] - 52.66, top, 105.32, 22, cm(row.percent / 50))
            c = "#102E41" if row.percent < 35 else "#FFFFFF"
            text(xx[j], top + 6.3, f"{row.percent:.1f}%", 6.88, True, "center", c)
            text(
                xx[j],
                top + 15.52,
                f"{row.positive:,}/{row.records:,}",
                6.45,
                False,
                "center",
                c,
            )
    for i in range(128):
        rect(13.4 + i * 136.4 / 128, 200.6, 136.4 / 128 + 0.05, 5.2, cm(i / 127))
    text(5.92, 203.2, "0", 6.45, colour=mute)
    text(153.9, 203.2, "50%", 6.45, colour=mute)
    text(
        W - 5.7,
        203.2,
        "All three detected / total in group",
        6.45,
        align="right",
        colour=mute,
    )
    buf = BytesIO()
    fig.savefig(buf, format="pdf", metadata={"CreationDate": None})
    plt.close(fig)
    new = fitz.open(stream=buf.getvalue(), filetype="pdf")
    page = original[0]
    assert len(page.get_contents()) == 2
    page.set_contents(page.get_contents()[0])
    original.xref_set_key(
        page.xref,
        "Resources",
        f"<< /XObject << /fzFrm0 {page.get_xobjects()[0][0]} 0 R >> >>",
    )
    page.show_pdf_page(fitz.Rect(0, page.rect.height - H, W, page.rect.height), new, 0)
    original.save(out / "BiomeMAG_FigureS1.pdf", garbage=4, deflate=True)


supplementary()
for name in [
    "BiomeMAG_Figure1",
    "Figure1_with_points",
    "BiomeMAG_Fig1d",
    "BiomeMAG_FigureS1",
]:
    d = fitz.open(out / (name + ".pdf"))
    p = d[0]
    assert not p.get_images()
    print(name, p.rect, len(p.get_text()), len(p.get_drawings()))
    if name == "BiomeMAG_FigureS1":
        assert all(
            f"{s.positive:,}/{s.records:,}" in p.get_text()
            for s in joint[joint.group != "Pooled"].itertuples()
        )
    if name != "BiomeMAG_Fig1d":
        supp = "FigureS1" in name
        ref = fitz.open(src / ("FigS1_original.pdf" if supp else "Fig1_original.pdf"))
        assert p.get_text() == ref[0].get_text() or supp

        def raster(page):
            pix = page.get_pixmap(matrix=fitz.Matrix(3, 3))
            return np.frombuffer(pix.samples, dtype=np.uint8).reshape(
                pix.height, pix.width, 3
            )

        dif = np.any(raster(p) != raster(ref[0]), axis=-1)
        ys, xs = np.where(dif)
        print(
            "Changed area at 3x in points",
            xs.min() / 3,
            ys.min() / 3,
            xs.max() / 3,
            ys.max() / 3,
        )
        if supp:
            assert ys.min() / 3 > 219
        else:
            assert (
                xs.min() / 3 > 215
                and xs.max() / 3 < 427
                and ys.min() / 3 > 235
                and ys.max() / 3 < 330
            )
from scipy.signal import find_peaks

observed = read("bandwidth_check.csv")
for bw in [100, 150, 200, 250]:
    c = x.loc[x.habitat4.eq("Inland water"), "CDS"]
    y = gaussian_filter1d(np.bincount(c) / len(c), bw, mode="reflect", truncate=5)
    peaks = find_peaks(y, prominence=0.04 * y.max())[0]
    assert (
        ",".join(map(str, peaks))
        == observed.loc[
            (observed.group == "Inland water") & (observed.bandwidth_CDS == bw),
            "peak_positions_CDS",
        ].item()
    )
confirmed = v.loc[~v.identity_not_confirmed]
assert (
    len(confirmed) > 0
    and confirmed.groupby("n50_all_quartile").All.mean().is_monotonic_increasing
)

# Match the final panel f. Keep the original bars and update the sample labels.
with fitz.open(out / "Figure1_with_points.pdf") as d:
    page = d[0]
    page.add_redact_annot(fitz.Rect(309, 396, 371, 477), fill=(1, 1, 1))
    page.apply_redactions(images=0, graphics=0)
    for i, (name, n) in enumerate(
        [("Full catalogue", len(cat))]
        + [
            (r.threshold + " representatives", r.representative_MAGs)
            for r in totals.itertuples()
        ]
    ):
        for j, label in enumerate([name, f"({n:,} MAGs)"]):
            page.insert_text(
                (
                    369 - fitz.get_text_length(label, fontsize=6.4),
                    404.8 + 29.95 * i + 7.7 * j,
                ),
                label,
                fontsize=6.4,
                color=(0.12, 0.19, 0.24) if not j else (0.18, 0.33, 0.46),
            )
    d.save(out / "Figure1.pdf", garbage=4, deflate=True)
