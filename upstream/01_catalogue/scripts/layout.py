"""Panel dimensions, type and export settings for the environmental MAG and CA figures."""

import os, json, sys
from pathlib import Path
import numpy as np, pandas as pd, matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import fontManager
from matplotlib.patches import Rectangle, Wedge, Polygon
from matplotlib.lines import Line2D
from matplotlib.ticker import StrMethodFormatter, NullLocator, FixedLocator
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "tables"
REF = ROOT / "refs"
DEST = ROOT / "figures"
for path in REF.glob("LiberationSans*.ttf"):
    fontManager.addfont(str(path))
mpl.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Liberation Sans", "Arial", "DejaVu Sans"],
        "svg.fonttype": "none",
        "svg.hashsalt": "MAGdbhabitat",
        "pdf.fonttype": 42,
        "font.size": 7,
        "axes.labelsize": 7.4,
        "axes.linewidth": 0.53,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.labelpad": 3,
        "xtick.major.width": 0.5,
        "ytick.major.width": 0.5,
        "xtick.major.size": 2.7,
        "ytick.major.size": 2.7,
        "xtick.major.pad": 2,
        "ytick.major.pad": 2,
        "xtick.labelsize": 6.6,
        "ytick.labelsize": 6.6,
        "legend.frameon": False,
        "lines.solid_capstyle": "round",
        "figure.dpi": 145,
        "path.simplify": False,
        "text.color": "#171717",
        "axes.unicode_minus": False,
    }
)


def tab(n):
    return pd.read_csv(
        DATA / (n + ".csv"), encoding="utf-8-sig", float_precision="round_trip"
    )


VIEW = "habitat"
COL = tab(VIEW + "_colours").set_index("group").colour.to_dict()
fmt = StrMethodFormatter("{x:,.0f}")
INK = "#171717"
STEEL = "#475765"
RED = "#c42a32"
SHEETS = {
    "Figure1": (
        183,
        194.5,
        {
            "a": (0, 0, 121.5, 74),
            "b": (121.5, 0, 61.5, 74),
            "c": (0, 74, 71.5, 50.5),
            "d": (71.5, 74, 111.5, 50.5),
            "e": (0, 124.5, 75, 70),
            "f": (75, 124.5, 108, 70),
        },
    ),
    "FigureS1": (
        183,
        197,
        {
            "S1a": (0, 0, 183, 66),
            "S1b": (0, 66, 90, 72),
            "S1c": (90, 66, 93, 72),
            "S1d": (0, 138, 183, 59),
        },
    ),
    "FigureS2": (
        183,
        152,
        {"S2a": (0, 0, 75, 76), "S2b": (75, 0, 108, 76), "S2c": (0, 76, 183, 76)},
    ),
    "FigureS3": (
        183,
        197,
        {"S3a": (0, 0, 183, 71), "S3b": (0, 71, 183, 61), "S3c": (0, 132, 183, 65)},
    ),
    "Figure1ef": (183, 70, {"e": (0, 0, 75, 70), "f": (75, 0, 108, 70)}),
}


class Canvas:
    def __init__(self, f, key, left, top, w, h):
        self.f = f
        self.key = key
        self.left = left
        self.top = top
        self.w = w
        self.h = h
        self.ax = self.box(0, 0, w, h, "base")
        self.ax.set(xlim=(0, w), ylim=(h, 0))
        self.ax.axis("off")

    def box(self, x, y, w, h, name="plot"):
        fw, fh = self.f.get_size_inches() * 25.4
        ax = self.f.add_axes(
            [(x + self.left) / fw, 1 - (y + self.top + h) / fh, w / fw, h / fh]
        )
        ax.set_gid("panel_" + self.key + "_" + name + "_" + str(len(self.f.axes)))
        return ax

    def note(self, x, y, s, sz=7.2, align="left", weight="normal", color=INK, **kw):
        return self.ax.text(
            x,
            y,
            s,
            fontsize=sz,
            ha=align,
            va="center",
            weight=weight,
            color=color,
            linespacing=1.16,
            clip_on=False,
            **kw,
        )

    def title(self, s, sz=7.75):
        self.note(1.25, 3.65, self.key[-1], 10.5, weight="bold", color="black")
        self.note(7.7, 3.65, s, sz)

    def rule(self, x, y, xx, yy, color="#b5bfc9", lw=0.48):
        self.ax.plot([x, xx], [y, yy], color=color, lw=lw, clip_on=False)


def page(w, h):
    return plt.figure(figsize=(w / 25.4, h / 25.4), facecolor="white")


def save(f, n):
    d = DEST / n
    d.parent.mkdir(parents=True, exist_ok=True)
    formats = os.environ.get("FIG_FORMATS", "pdf,svg,png,tiff").split(",")
    for ext in formats:
        if ext == "pdf":
            f.savefig(
                d.with_suffix(".pdf"),
                dpi=600,
                metadata={"CreationDate": None},
                facecolor="white",
            )
        elif ext == "svg":
            f.savefig(
                d.with_suffix(".svg"),
                dpi=600,
                metadata={"Date": None},
                facecolor="white",
            )
        elif ext == "tiff" and "png" in formats[: formats.index("tiff")]:
            with Image.open(d.with_suffix(".png")) as im:
                im.convert("RGB").save(
                    d.with_suffix(".tiff"), compression="tiff_lzw", dpi=(600, 600)
                )
        else:
            f.savefig(d.with_suffix("." + ext), dpi=600, facecolor="white")
    plt.close(f)
    print("saved", n, flush=True)


def single(key, draw):
    name = next(k for k, (w, h, panels) in SHEETS.items() if key in panels)
    _, _, w, h = SHEETS[name][2][key]
    f = page(w, h)
    draw(Canvas(f, key, 0, 0, w, h))
    save(f, "panels/" + ("Figure1_" + key if len(key) == 1 else "Figure" + key))


def title_number(v):
    return f"{v:,}"
