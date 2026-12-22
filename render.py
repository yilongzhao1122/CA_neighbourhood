"""Render PDF figures in manuscript order, with isolated working directories."""

from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import shutil
import subprocess
import sys

from scripts.inputs import FILES

ROOT = Path(__file__).resolve().parent
CATALOGUE = "01_catalogue"
DIVERSITY = "02_diversity"
TREES = "03_phylogeny"
CONTEXT = "04_neighbourhoods"
ISOLATES = "05_isolates"
STRUCTURE = "S02_structures"
# Top and bottom crop positions in PDF points remove legacy captions only.
FIGURES = {
    "F1": (CATALOGUE, "out/Figure1.pdf", None),
    "F2": (DIVERSITY, "export/Figure2.pdf", None),
    "F3": (TREES, "export/Fig3.pdf", (35, 777)),
    "F4": (CONTEXT, "result/Figure4.pdf", None),
    "F5": (ISOLATES, "figures/Figure_5.pdf", None),
    "S1": (CATALOGUE, "out/BiomeMAG_FigureS1.pdf", None),
    "S2": (STRUCTURE, "BiomeMAG_FigS5_CAVER.pdf", (0, 454)),
    "S3": (DIVERSITY, "export/S3.pdf", None),
    "S4": (TREES, "export/S4_source.pdf", (42, 244)),
    "S5": (TREES, "export/S5.pdf", None),
    **{f"S{k}": (CONTEXT, f"result/S{k}.pdf", None) for k in range(6, 12)},
    "S12": (ISOLATES, "figures/Supplementary_Figure_12.pdf", None),
}


def filename(key):
    num = int(key[1:])
    if key.startswith("F"):
        return f"main/Figure_{num:02}.pdf"
    return f"supplementary/Supplementary_Figure_{num:02}.pdf"


def export(source, target, bounds, key):
    import fitz

    target.parent.mkdir(parents=True, exist_ok=True)
    with fitz.open(source) as doc:
        assert len(doc) == 1
        page = doc[0]
        if bounds:
            page.set_cropbox(fitz.Rect(0, bounds[0], page.rect.width, bounds[1]))
        doc.set_metadata({"title": key, "creator": "BiomeMAG figure scripts"})
        doc.save(target, garbage=4, deflate=True)
    with fitz.open(target) as pdf:
        page = pdf[0]
        proof = page.get_pixmap(matrix=fitz.Matrix(0.5, 0.5), colorspace=fitz.csGRAY)
        if min(proof.samples) > 180 or not page.get_text().strip():
            raise ValueError(f"Empty or unreadable figure {key}")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, default=Path("inputs"))
    parser.add_argument("--out", type=Path, default=Path("output"))
    parser.add_argument("--only", nargs="+", choices=list(FIGURES))
    parser.add_argument("--list", action="store_true")
    parser.add_argument(
        "--check",
        action="store_true",
        help="Check presence of required local files and stop",
    )
    args = parser.parse_args()
    keys = [k for k in FIGURES if not args.only or k in args.only]
    modules = {FIGURES[k][0] for k in keys}
    needed = [Path(p) for p in FILES if Path(p).parts[0] in modules]
    if args.list:
        for key in keys:
            print(key, FIGURES[key][0], filename(key), sep="\t")
        return
    missing = [str(p) for p in needed if not (args.inputs / p).is_file()]
    if missing:
        parser.error(
            "Missing local inputs in " + str(args.inputs) + "\n" + "\n".join(missing)
        )
    if args.check:
        print(f"{len(needed)} input paths present for {len(keys)} requested figures.")
        return
    if any((args.out / filename(k)).exists() for k in keys):
        parser.error("Output already exists. Choose a fresh --out directory.")
    with TemporaryDirectory(prefix="biomemag_") as tmp:
        work = Path(tmp)
        complete = set()
        for key in keys:
            module, source, bounds = FIGURES[key]
            if module not in complete:
                for p in needed:
                    if p.parts[0] != module:
                        continue
                    (work / p).parent.mkdir(parents=True, exist_ok=True)
                    shutil.copyfile(args.inputs / p, work / p)
                for p in (ROOT / "figures" / module).glob("*.py"):
                    shutil.copyfile(p, work / module / p.name)
                entry = ["FigGeometry.py"] if module == STRUCTURE else ["plot.py"]
                if module == TREES:
                    entry.append("fast")
                subprocess.run(
                    [sys.executable, *entry],
                    cwd=work / module,
                    check=True,
                    env={
                        **os.environ,
                        "MPLBACKEND": "Agg",
                        "OPENBLAS_NUM_THREADS": "1",
                    },
                )
                complete.add(module)
            export(
                work / module / source, work / "publish" / filename(key), bounds, key
            )
            print("Validated", filename(key), flush=True)
        for key in keys:
            dest = args.out / filename(key)
            dest.parent.mkdir(parents=True, exist_ok=True)
            with (
                (work / "publish" / filename(key)).open("rb") as original,
                dest.open("xb") as stream,
            ):
                shutil.copyfileobj(original, stream)


if __name__ == "__main__":
    main()
