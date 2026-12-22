from pymol import cmd
from pathlib import Path
import csv, sys, numpy as np
from pymol.cgo import CYLINDER


def prepare(sid):
    cmd.reinitialize()
    g = sid in ["1QRM", "9QEV"]
    target = "1QRM" if g else "3VQJ"
    cmd.load(sid + ".pdb", "enzyme")
    if target != sid:
        cmd.load(target + ".pdb", "ref")
        sel = " and chain A and name CA and polymer.protein"
        pr = cmd.super("enzyme" + sel, "ref" + sel, cycles=4)
        print(sid, pr[:3])
        cmd.delete("ref")
    zn = np.array(cmd.get_atom_coords("enzyme and chain A and elem Zn"))
    return zn


from pymol.cgo import COLOR, SPHERE
import json


def norm(v):
    return v / np.linalg.norm(v)


def camera(z, x):
    z = norm(np.array(z, float))
    y = norm(np.cross(z, x))
    return np.stack([np.cross(y, z), y, z])


def render(sid, n, save=False):
    zn = prepare(sid)
    g = sid in ("1QRM", "9QEV")
    C = (
        camera([0.03, -1, -0.095], [1, 0, 0.20])
        if g
        else camera([-1, 0.39, -0.145], [0, -1, 0.14])
    )
    if not g:
        root = Path("output") / (sid + "_water_0.9_1") / "out"
        rows = list(
            csv.reader(
                open(root / "analysis/tunnel_profiles.csv"), skipinitialspace=True
            )
        )
        path = np.array([list(map(float, rows[i][13:])) for i in [1, 2, 3, 6]]).T
        mat = np.array(cmd.get_object_matrix("enzyme")).reshape(4, 4)
        path[:, :3] = path[:, :3] @ mat[:3, :3].T + mat[:3, 3] - zn
        print("start end", path[[0, -1]])
    cmd.set("orthoscopic", 1)
    cmd.set("ray_shadows", 0)
    cmd.set("antialias", 1)
    cmd.set("max_threads", 4)
    cmd.set("specular", 0.2)
    cmd.set("ambient", 0.49)
    cmd.set("ray_opaque_background", 1)
    cmd.bg_color("white")
    cmd.set("depth_cue", 0)
    cmd.set("ray_trace_fog", 0)
    cmd.set("cartoon_fancy_helices", 0)
    cmd.set("cartoon_flat_sheets", 1)
    cmd.set("cartoon_loop_radius", 0.24)
    cmd.set("cartoon_oval_length", 1.28)
    cmd.set("cartoon_oval_width", 0.24)
    cmd.set("stick_radius", 0.245)
    cmd.set("stick_ball", 1)
    cmd.set("stick_ball_ratio", 1.1)
    for k, v in {
        "rest": "#C9D5DB",
        "subunit": "#A1B7C6",
        "copper": "#E58534",
        "purple": "#9766B3",
        "cyan1": "#189895",
        "light1": "#5AC1B9",
        "lowN": "#3E61BB",
        "oRed": "#D94037",
        "zinc1": "#363B56",
        "gold1": "#E6B41E",
    }.items():
        cmd.set_color(k, [int(v[i : i + 2], 16) / 255 for i in [1, 3, 5]])
    cmd.hide("everything")
    cmd.color("rest")
    cmd.color("subunit", "chain A")
    cmd.select("metal", "enzyme and chain A and elem Zn")
    cmd.show("spheres", "metal")
    cmd.color("zinc1", "metal")
    cmd.set("sphere_scale", 0.80, "metal")
    cmd.select("ligands", "byres ((enzyme and elem N+S) within 2.6 of metal)")
    cmd.select("molSite", "ligands and not name N+C+O+OXT")
    cmd.show("sticks", "molSite")
    cmd.set("cartoon_transparency", 0.25, "enzyme")

    def colored(sel, c):
        cmd.color(c, sel)
        cmd.set("cartoon_transparency", 0, sel)

    def sticks(sel, col):
        cmd.show("sticks", "(" + sel + ") and not name N+C+O+OXT")
        cmd.color(col, "(" + sel + ") and elem C")

    def atomgroup(name, sel):
        cmd.select(name, "enzyme and (" + sel + ")")

    term = "none"
    if g:
        if sid == "1QRM":
            term = "chain B and resi 193-211"
            acid = "chain A and resi 84-92"
            extra = "chain A and resi 62+84"
            bb = "chain B and resi 202"
        else:
            term = "chain B and resi 145-166"
            acid = "chain A and resi 67-70"
            extra = "chain A and resi 46"
            bb = "chain B and resi 159"
        atomgroup("terminalHelix", term)
        atomgroup("surfaceLoop", acid)
        colored("terminalHelix", "cyan1")
        colored("surfaceLoop", "copper")
        sticks(extra, "copper")
        sticks(bb, "cyan1")
    else:
        if sid == "3VQJ":
            atomgroup("helix5", "chain A and resi 117-129")
            atomgroup("extraLoop", "chain A and resi 150-158")
            colored("helix5", "cyan1")
            colored("extraLoop", "copper")
        # Load CAVER profile samples and use the radius as B and vdW, following view_timeless.py.
        for i, (a, b, c, r) in enumerate(path):
            cmd.pseudoatom(
                "route",
                pos=list(zn + [a, b, c]),
                name="C",
                elem="C",
                resi=i + 1,
                b=float(r),
                vdw=float(r),
            )
        cmd.alter("route", "vdw=b")
        cmd.set_color("tunnel", [0.32, 0.22, 0.64])
        cmd.color("tunnel", "route")
        cmd.hide("everything", "route")
        cmd.show("dots", "route")
        cmd.set("dot_radius", 0.065)
        cmd.set("dot_density", 2)
        cmd.set("dot_solvent", 0)
        stem = []
        col = [0.35, 0.2, 0.60]
        for v1, v2 in zip(path, path[1:]):
            stem.extend([CYLINDER, *(zn + v1[:3]), *(zn + v2[:3]), 0.155, *col, *col])
        cmd.load_cgo(stem, "centerline")
    cmd.color("lowN", "enzyme and elem N")
    cmd.color("oRed", "enzyme and elem O")
    cmd.color("gold1", "enzyme and elem S")
    cmd.color("subunit", "ligands and elem C")
    cmd.set("cartoon_color", "rest", "enzyme")
    cmd.set("cartoon_color", "subunit", "enzyme and chain A")
    if g:
        cmd.set("cartoon_color", "copper", "surfaceLoop")
        cmd.set("cartoon_color", "cyan1", "terminalHelix")
    elif sid == "3VQJ":
        cmd.set("cartoon_color", "cyan1", "helix5")
        cmd.set("cartoon_color", "copper", "extraLoop")

    def view(center, w, h):
        o = zn + center @ C
        vf = h / 2 / np.tan(np.pi / 18)
        cmd.viewport(n, round(n * h / w))
        cmd.set_view(tuple(C.T.flatten()) + (0, 0, -vf, *o, vf - 60, vf + 65, -20))

    def picture(base, w, h):
        cmd.png(base + ".png", width=n, height=round(n * h / w), ray=1, quiet=1)

    cmd.show("cartoon", "enzyme")
    cmd.set("sphere_scale", 1.15, "metal")
    center = (cmd.get_coords("enzyme and name CA") - zn) @ C.T
    m = (center.max(0) + center.min(0)) / 2
    w = np.ptp(center[:, :2], axis=0).max() + 11
    view(m, w, w)
    if n >= 1000:
        n0 = n
        n = min(n, 820)
        picture(sid + "_all", w, w)
        n = n0
    cmd.scene("Assembly", "store")
    cmd.set("sphere_scale", 0.75, "metal")
    cmd.hide("cartoon", "enzyme")
    center = np.array([3.0, -3.8, 0]) if g else np.array([4.5, 4, 0])
    w = 43 if g else 34
    h = 35 if g else 28
    view(center, w, h)
    cmd.show("cartoon", "byres (enzyme within 13 of metal)")
    if g:
        cmd.show("cartoon", "byres (enzyme within 4 of (surfaceLoop or terminalHelix))")
    if sid == "3VQJ":
        cmd.show("cartoon", "byres (enzyme within 3 of (helix5 or extraLoop))")
    cmd.set("cartoon_transparency", 0.37, "enzyme")
    if g:
        cmd.set("cartoon_transparency", 0.13, "surfaceLoop or terminalHelix")
    if sid == "3VQJ":
        cmd.set("cartoon_transparency", 0.13, "helix5 or extraLoop")
    cmd.deselect()

    def pos(sel):
        q = ((cmd.get_coords("enzyme and (" + sel + ")") - zn) @ C.T - center).mean(0)
        return np.round([q[0] / w + 0.5, 0.5 - q[1] / h], 3).tolist()

    labels = {"Zn": pos("metal")}
    if g:
        for a in [62, 84, 202] if sid == "1QRM" else [46, 159]:
            ch = "B" if a in (159, 202) else "A"
            labels[str(a)] = pos(
                "chain " + ch + " and resi " + str(a) + " and not name C+O+N+CA"
            )
        labels["loop"] = pos("surfaceLoop")
        labels["helix"] = pos("terminalHelix")
    if sid == "3VQJ":
        labels["loop"] = pos("extraLoop")
        labels["helix"] = pos("helix5")
    print(sid, labels)
    picture(sid + "_local", w, h)
    cmd.scene("Pocket", "store")
    if save:
        cmd.viewport(1000, round(1000 * h / w))
        cmd.save(sid + ".pse")
    return labels


if __name__ == "__main__":
    k = int(sys.argv[1])
    ids = sys.argv[2:] or ["1G5C", "3VQJ"]
    labels = {s: render(s, k, k >= 1000) for s in ids}
    json.dump(labels, open("pos.json", "w"))
