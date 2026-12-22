from layout import *


def draw(c):
    n = tab("b_flow").set_index("stage").genomes
    t = tab("b_settings").iloc[0]
    p = tab("b_quality")
    c.title("Genome selection and quality")
    blue = "#4879a6"
    navy = "#193f64"
    gray = "#49525c"
    x = 1.35
    w = 58.55
    for i, (y, label) in enumerate(
        zip(
            [7, 16.2, 28.7, 37.9],
            [
                f"{n.input:,} input assemblies",
                f"{n.initial_qc:,} passing QC",
                f"{n.release:,} released assemblies",
                f"{n.environment:,} environmental MAGs",
            ],
        )
    ):
        h = 4.4 if i < 3 else 4.95
        c.ax.add_patch(
            Rectangle(
                (x, y),
                w,
                h,
                fc="#ecf5fb" if i < 3 else "#ddebfa",
                ec="#72a0c7" if i < 3 else "none",
                lw=0.43,
                ls=(0, (3, 2)),
            )
        )
        for u in [x, x + w - 0.78] if i < 3 else [x]:
            c.ax.add_patch(Rectangle((u, y), 0.78, h, fc=blue, ec="none"))
        c.note(
            x + w / 2,
            y + h / 2 - 0.04,
            label,
            7.05 if i < 3 else 7.48,
            "center",
            "normal" if i < 3 else "bold",
            navy,
        )
        if i < 3:
            c.ax.annotate(
                "",
                xy=(4.25, [15.65, 28.1, 37.35][i]),
                xytext=(4.25, y + 4.85),
                arrowprops=dict(
                    arrowstyle="-|>",
                    color="#455660",
                    lw=0.62,
                    shrinkA=0,
                    shrinkB=0,
                    mutation_scale=6.45,
                ),
            )
    c.note(
        32.45,
        13.77,
        f"CheckM2   ≥{t.completeness:g}% complete, ≤{t.contamination:g}% contamination",
        6.22,
        "center",
        color=gray,
    )
    c.note(32.45, 22.1, "Dereplication (dRep)", 6.0, "center", color=gray)
    c.note(
        32.45,
        24.63,
        f"Primary ANI {t.primary_ANI:.0%}  ·  Secondary ANI {t.secondary_ANI:.0%}",
        6.0,
        "center",
        color=gray,
    )
    c.note(
        32.45,
        27.14,
        f"Alignment fraction ≥{t.min_coverage:.0%} (larger fraction)",
        6.0,
        "center",
        color=gray,
    )
    c.note(32.45, 35.52, "Environmental MAG selection", 6.24, "center", color=gray)
    cx = 13.15
    cy = 58.45
    radius = 10.75
    ang = -135.0
    for j in [0, 1, 2]:
        row = p.iloc[j]
        end = ang + row.genomes / p.genomes.sum() * 360
        c.ax.add_patch(
            Wedge((cx, cy), radius, ang, end, ec="#272727", fc=row.colour, lw=0.65)
        )
        ang = end
    lines = [
        ("Completeness <70% or", "contamination >5%"),
        ("70% to <90% complete,", "≤5% contamination"),
        ("≥90% complete,", "≤5% contamination"),
    ]
    for j, (angle, yy) in enumerate([(-64, 49.05), (2, 58.79), (74, 68.6)]):
        ai = np.deg2rad(angle)
        px = cx + radius * np.cos(ai)
        py = cy + radius * np.sin(ai)
        xs = [px, 25.55, 27.9]
        ys = [py, yy, yy]
        c.ax.plot(xs, ys, lw=0.53, color="#343434", solid_capstyle="round")
        row = p.iloc[j]
        c.note(
            28.8,
            yy - 3.3,
            f"{row.genomes:,}  ({row.percent:.1f}%)",
            6.52,
            weight="bold",
        )
        c.note(28.8, yy + 1.36, "\n".join(lines[j]), 6.16)


if __name__ == "__main__":
    single("b", draw)
