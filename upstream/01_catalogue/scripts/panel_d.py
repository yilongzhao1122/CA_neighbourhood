from layout import *


def draw(c):
    z = tab("d_points")
    z["colour"] = z["group"].map(COL)
    all_stats = tab("d_boxes")
    all_rr = tab("d_rRNA")
    stats = all_stats[all_stats.group.eq("All")]
    rr = all_rr[all_rr.group.eq("All")]
    c.title(f"Assembly quality (n = {stats.n.iloc[0]:,} MAGs)", 7.85)
    pos = [(6.7, 11.1), (25.7, 11.1), (46.15, 11.1), (66.6, 11.1)]
    limits = [(47, 103), (-0.6, 10.6), (0.23, 15000), (0.61, 23000)]
    ticks = [
        [50, 60, 70, 80, 90, 100],
        [0, 2, 4, 6, 8, 10],
        [1, 10, 100, 1000, 10000],
        [1, 10, 100, 1000, 10000],
    ]
    labels = [
        "Completeness\n(%)",
        "Contamination\n(%)",
        "Contig N50\n(kb)",
        "Number of\ncontigs",
    ]
    for j, v in enumerate(stats.itertuples()):
        left, width = pos[j]
        a = c.box(left, 9.6, width, 30.95, v.key)
        a.set_yscale(v.scale)
        a.set_xlim(-0.66, 0.66)
        a.set_ylim(*limits[j])
        a.set_xticks([])
        a.spines["bottom"].set_visible(False)
        a.set_yticks(ticks[j], [f"{x:,}" for x in ticks[j]], fontsize=6.12)
        a.yaxis.set_minor_locator(NullLocator())
        a.tick_params(axis="y", pad=1.35, length=2.1)
        a.bxp(
            [
                dict(
                    q1=v.q1,
                    med=v.median,
                    q3=v.q3,
                    whislo=v.minimum,
                    whishi=v.maximum,
                    fliers=[],
                )
            ],
            positions=[0],
            widths=[0.78],
            capwidths=[0.39],
            showfliers=False,
            manage_ticks=False,
            boxprops={"lw": 0.62},
            medianprops={"lw": 0.95, "color": INK, "zorder": 5},
            whiskerprops={"lw": 0.54},
            capprops={"lw": 0.59},
        )
        a.scatter(
            z.jitter,
            z[v.key] / v.divisor,
            s=3.4,
            c=z.colour,
            alpha=0.76,
            lw=0.06,
            edgecolors="white",
            zorder=3,
        )
        c.note(left + width / 2 - 0.8, 45.35, labels[j], 6.6, "center")
    # Separate the assessed subset from the four full-catalogue distributions.
    c.ax.plot([79.45, 79.45], [1.3, 48.8], lw=0.62, ls=(0, (2, 2)), color="#B3C3D0")
    assert rr.assessed.nunique() == 1 and rr.marker.tolist() == [
        "5S",
        "16S",
        "23S",
        "All",
    ]
    c.note(96, 2.6, "rRNA detected (%)", 7.05, "center", "bold", "#273D53")
    c.note(
        96,
        6.4,
        f"90/5, n = {rr.assessed.iloc[0]:,} assessed",
        6.32,
        "center",
        color="#354E64",
    )
    a = c.box(87.05, 9.6, 23.6, 30.95, "rRNA")
    a.set(xlim=(-0.53, 3.53), ylim=(0, 100))
    a.set_xticks(range(4), rr.marker, fontsize=6.22)
    a.set_yticks([0, 25, 50, 75, 100], ["0", "25", "50", "75", "100"], fontsize=6.15)
    a.tick_params(axis="y", length=1.7, pad=1.3)
    a.tick_params(axis="x", length=0, pad=3)
    a.bar(range(4), [100] * 4, width=0.84, color="#ECEFF3", edgecolor="none")
    a.bar(
        range(4),
        rr.percent,
        width=0.84,
        color=["#5B7A99"] * 3 + ["#2F4F6F"],
        edgecolor="none",
    )
    for i, v in enumerate(rr.percent):
        a.text(
            i,
            v + 6.4,
            f"{v:.1f}",
            fontsize=5.88,
            va="center",
            ha="center",
            color="#213D54",
            weight="bold" if i == 3 else "normal",
        )
    c.note(98.8, 48.1, "All = 5S, 16S and 23S", 5.87, "center", color="#354E64")


if __name__ == "__main__":
    single("d", draw)
