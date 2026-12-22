"""Shared rarefaction and UpSet geometry. Axes are specified in mm."""

from layout import *


def rare(c, table, checks=None):
    g = tab(table)
    N = int(g.number_drawn.iloc[-1])
    top = 3300 if checks else 2900
    c.title(
        f"Candidate CA and CA-like proteins in {N:,} "
        + ("MAGs" if checks else "representatives"),
        7.52,
    )
    a = c.box(14.8, 12.45, 56, 45.95, "curves")
    a.spines[["top", "right"]].set_visible(True)
    for k, clr in [("expected_all", "black"), ("expected_non_singletons", "#aaaaaa")]:
        a.plot(g.number_drawn, g[k], color=clr, lw=1.42, zorder=3)
    a.set(xlim=(0, N), ylim=(-80, top))
    a.set_ylabel("Expected number of protein clusters", fontsize=7.18)
    a.set_yticks(np.arange(0, top + 1, 500))
    a.yaxis.set_major_formatter(fmt)
    ticks = [int(N * u + 0.5) for u in (0, 0.25, 0.5, 0.75, 1)]
    a.set_xticks(ticks, [f"{v:,}" for v in ticks], fontsize=6.12)
    a.set_xlabel("Number of genomes sampled", fontsize=7.14)
    for v, label in zip(
        [0.25, 1 / 3, 0.5, 0.75, 1], ["1/4", "1/3", "1/2", "3/4", "All"]
    ):
        a.plot([v * N] * 2, [top, top * 1.023], lw=0.5, clip_on=False, c="black")
        a.annotate(
            label,
            (v * N, top),
            xytext=(0, 4),
            textcoords="offset points",
            va="bottom",
            ha="center",
            fontsize=6.18,
        )
    a.text(0.384 * N, 0.875 * top, "All candidate PCs", fontsize=6.8, ha="center")
    a.text(
        0.64 * N,
        0.264 * top,
        "Carried by ≥2 genomes\nin the full cohort",
        fontsize=6.72,
        ha="center",
        linespacing=1.12,
    )
    if not checks:
        return
    cp = tab(checks)
    for i, v in enumerate(cp.itertuples()):
        x = v.number_drawn
        lo = v.expected_non_singletons
        hi = v.expected_all
        mid = (lo + hi) / 2
        gap = (top + 80) * 4.65 / (45.95 * 72 / 25.4)
        pieces = [(lo, mid - gap), (mid + gap, hi)] if i in (2, 3) else [(lo, hi)]
        for bottom, upper in pieces:
            a.plot([x, x], [bottom, upper], lw=0.9, c=RED, zorder=4, clip_on=False)
        for yy in (lo, hi):
            a.plot(
                [x - N * 0.009, x + N * 0.009],
                [yy] * 2,
                c=RED,
                lw=0.86,
                clip_on=False,
                zorder=5,
            )
        text = f"{v.difference_percent:.2f}%"
        if i < 2:
            y1 = [2020, 1130][i]
            w = [0.149, 0.33][i] * N
            a.plot(
                [x, x, w + 0.077 * N] if i == 0 else [x, x],
                [hi, y1, y1] if i == 0 else [lo, y1 + gap],
                c=RED,
                lw=0.45,
                ls=(0, (2, 1.7)),
                zorder=4,
            )
            a.text(
                w,
                y1,
                text,
                c=RED,
                fontsize=6.26,
                fontweight="bold",
                va="center",
                ha="center",
                zorder=6,
            )
        else:
            a.text(
                x if i < 4 else x - 0.024 * N,
                mid,
                text,
                c=RED,
                fontsize=6.18,
                fontweight="bold",
                ha="center" if i < 4 else "right",
                va="center",
                zorder=6,
            )


def upset(c, intersections, margins, balanced=False):
    data = tab(intersections)
    metric = "expected" if balanced else "clusters"
    s = tab(margins).sort_values(metric, kind="stable")
    total = int(data.clusters.sum())
    title = (
        f"Expected PC intersections at {s.depth.iloc[0]:,} MAGs per habitat"
        if balanced
        else f"{total:,} CA and CA-like PCs in MAGs with a habitat assignment"
    )
    c.title(title, 7.68)
    c.note(
        106,
        8.1,
        (
            "Expected union = {:,.1f} PCs".format(data.expected.sum())
            if balanced
            else "375 additional PCs occurred only in unclassified MAGs"
        ),
        6.25,
        "right",
        color=STEEL,
    )
    data = data.loc[data.shown].copy()
    assert len(data) == 15
    members = data[s.group].to_numpy(dtype=int)
    x = np.arange(len(data))
    y = np.arange(len(s))
    cols = s.colour.tolist()
    bc = [cols[v.argmax()] if v.sum() == 1 else "#3b3b3b" for v in members]
    top = 12.45
    bh = 27.35
    mh = 18.6
    left = 38.5
    wide = 106.3 - left
    a = c.box(left, top, wide, bh, "intersections")
    lim = max(data[metric]) * 1.15
    a.bar(x, data[metric], width=0.63, color=bc, linewidth=0)
    for i, v in enumerate(data[metric]):
        a.annotate(
            f"{v:.0f}" if balanced else f"{v:,}",
            (i, v),
            xytext=(0, 1.8),
            textcoords="offset points",
            ha="center",
            va="bottom",
            fontsize=5.95,
        )
    a.set(xlim=(-0.9, len(x) - 0.1), ylim=(0, lim), xticks=[])
    a.set_ylabel(
        "Expected number of PCs" if balanced else "Intersection size", fontsize=7.15
    )
    a.set_yticks(np.arange(0, lim, 150 if balanced else 200))
    a.spines["bottom"].set_visible(False)
    a.get_yticklabels()[0].set_verticalalignment("bottom")
    b = c.box(left, top + bh, wide, mh, "membership")
    b.set_xlim(a.get_xlim())
    b.set_ylim(len(y) - 0.5, -0.5)
    b.axis("off")
    for j in y[::2]:
        b.axhspan(j - 0.5, j + 0.5, color="#f5f5f5", lw=0)
    b.scatter(
        np.repeat(x, len(y)),
        np.tile(y, len(x)),
        s=4.6,
        color="#dedede",
        edgecolors="none",
    )
    for i, v in enumerate(members):
        k = np.flatnonzero(v)
        b.plot([i, i], [k.min(), k.max()], color="#242424", lw=0.64)
        b.scatter(
            [i] * len(k), k, s=7.65, c=[cols[u] for u in k], edgecolors="none", zorder=3
        )
    d = c.box(3.5, top + bh, 18.4, mh, "marginal")
    d.barh(y, s[metric], color=cols, height=0.49, linewidth=0)
    d.set_ylim(b.get_ylim())
    d.set_xlim(s[metric].max() * 1.05, 0)
    d.set_yticks([])
    d.set_xticks(np.arange(0, s[metric].max() * 1.05, 400 if balanced else 600))
    d.xaxis.set_major_formatter(fmt)
    d.tick_params(axis="x", labelsize=6.0)
    d.spines["left"].set_visible(False)
    d.set_xlabel("Expected clusters" if balanced else "Protein clusters", fontsize=7.05)
    for j, label in enumerate(s.group):
        c.note(36.95, top + bh + (j + 0.5) * mh / len(s), label, 6.25, "right")
