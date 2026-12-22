from layout import *


def draw(c):
    q = tab("a_" + VIEW)
    N = tab("c_" + VIEW).genomes.sum()
    assert q.genomes.sum() > 0
    c.title(
        f"{q.genomes.sum():,} of {N:,} MAGs mapped to {len(q):,} grid cells (0.5° × 0.5°)",
        7.45,
    )
    b = c.box(2.8, 7, 117.7, 53.9, "map")
    b.set(xlim=(-180, 180), ylim=(-90, 90))
    b.axis("off")
    for xx in range(-180, 181, 30):
        b.axvline(xx, color="#d6dfe4", lw=0.21, zorder=1.15)
    for yy in range(-90, 91, 30):
        b.axhline(yy, color="#d6dfe4", lw=0.21, zorder=1.15)
    for ft in json.loads((REF / "world_land.geojson").read_text())["features"]:
        geom = ft["geometry"]
        for poly in (
            geom["coordinates"]
            if geom["type"] == "MultiPolygon"
            else [geom["coordinates"]]
        ):
            for j, ring in enumerate(poly):
                pts = np.asarray(ring, dtype=float).copy()
                pts[:, 0] = np.unwrap(pts[:, 0], period=360)
                if abs(pts[0, 0] - pts[-1, 0]) > 350:
                    pts = np.vstack((pts, [[180, -90], [-180, -90]]))
                for shift in [-360, 0, 360]:
                    p = pts + [shift, 0]
                    if p[:, 0].max() <= -180 or p[:, 0].min() >= 180:
                        continue
                    b.add_patch(
                        Polygon(
                            p,
                            closed=True,
                            edgecolor="none",
                            facecolor="#e4e6e7" if j == 0 else "white",
                        )
                    )
    sizes = np.array([0.93, 1.36, 1.85, 2.42, 3.15])
    from matplotlib.collections import PolyCollection

    verts = []
    col = []
    b.figure.canvas.draw()
    q = q.sort_values("genomes", ascending=False, kind="stable")
    dx = 360 / 117.7 * 25.4 / 72
    dy = 180 / 53.9 * 25.4 / 72
    for row in q.to_dict("records"):
        n = row["genomes"]
        radius = sizes[np.searchsorted([4, 24, 99, 499], n)] / 2
        ang = np.pi / 2
        for group, v in COL.items():
            if not row[group]:
                continue
            span = 2 * np.pi * row[group] / n
            a = np.linspace(ang, ang + span, max(4, int(40 * span / (2 * np.pi)) + 1))
            pt = np.c_[np.cos(a) * radius * dx, np.sin(a) * radius * dy]
            if row[group] != n:
                pt = np.vstack(([0, 0], pt))
            verts.append(pt + [row["final_lon"], row["final_lat"]])
            col.append(v)
            ang += span
    b.add_collection(
        PolyCollection(
            verts,
            facecolors=col,
            edgecolors="white",
            linewidths=0.055,
            alpha=0.93,
            clip_on=False,
            zorder=2,
        )
    )
    handles = [
        Line2D([], [], marker="o", ms=4.35, ls="none", mec="none", mfc=COL[k], label=k)
        for k in COL
    ]
    c.ax.legend(
        handles=handles,
        ncols=len(handles),
        loc="center",
        bbox_to_anchor=(0.506, 1 - 64 / 74),
        borderaxespad=0,
        borderpad=0,
        fontsize=6.9,
        handletextpad=0.28,
        columnspacing=1.52,
        handlelength=0.95,
    )
    c.note(4.6, 69.45, "MAGs per grid cell", 6.6)
    for pos, size, lab in zip(
        [41, 54, 68.5, 84.8, 104], sizes, ["1–4", "5–24", "25–99", "100–499", "≥500"]
    ):
        c.ax.plot(pos, 69.45, "o", ms=size, mew=0.48, mfc="white", mec="#424242")
        c.note(pos + size * 0.176 + 1.0, 69.45, lab, 6.42)


if __name__ == "__main__":
    single("a", draw)
