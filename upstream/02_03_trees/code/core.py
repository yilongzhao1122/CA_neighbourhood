from pathlib import Path
import numpy as np, pandas as pd

root = Path(__file__).resolve().parents[1]
dest = root / "data"
gtdb = root / "gtdb"
trees = root / "trees"
pd.set_option("display.width", 180)


def save(t, file):
    t.to_csv(
        dest / file,
        index=False,
        sep="\t",
        na_rep="NA",
        compression={"method": "gzip", "mtime": 0} if file.endswith(".gz") else None,
    )


def rd(name, sub="data"):
    return pd.read_csv(
        next((root / sub).glob(name + "*.tsv*")), sep="\t", low_memory=False
    )


def protein(name):
    return rd(name, "protein/data")


groups = [
    "alpha",
    "beta",
    "gamma",
    "HHQ",
    "delta",
    "zeta",
    "theta_LCIB",
    "iota_MICAH",
    "iota_LCIP",
]
labels = [
    "α-CA",
    "β-CA",
    "γ-CA",
    "α-like HHQ",
    "δ-like",
    "ζ-like",
    "θ/LCIB-like",
    "ι-like (PF27546)",
    "ι-like (LCIP63)",
]
trees9 = [
    "alpha_HHQ",
    "beta",
    "CsoSCA",
    "gamma",
    "delta",
    "zeta",
    "theta",
    "iota_MICAH",
    "iota_LCIP",
]
names = dict(
    zip(
        trees9,
        ["α-CA and α-like HHQ", "β-CA (PF00484)", "β-CA (CsoSCA)", "γ-CA", *labels[4:]],
    )
)
snames = ["GTDB", "SPIRE", "In-house", "SMAG", "GOMC", "GROWdb"]
sources = dict(
    zip(
        [
            "gtdb_legacy",
            "spire_2024",
            "mengyin_legacy",
            "smag_2023",
            "gomc_2024",
            "growdb_2025",
        ],
        snames,
    )
)
sources["legacy_unresolved"] = "In-house"


def load():
    x = rd("genomes").set_index("mag_key")
    l = protein("Table_S9_")
    x["collection"] = x.source.map(sources)
    z = (
        l.groupby(["mag_key", "CA_class"])
        .size()
        .unstack()
        .reindex(index=x.index, columns=groups)
        .fillna(0)
        .astype(int)
    )
    assert (z.sum(axis=1).gt(0) == x.carrier).all()
    x = x.join(z)
    x["any"] = x.carrier.astype(int)
    for sub in ["CsoSCA", "beta"]:
        x["CsoSCA" if sub == "CsoSCA" else "PF00484"] = (
            l[l.tree == sub].mag_key.value_counts().reindex(x.index, fill_value=0)
        )
    assert x.PF00484.add(x.CsoSCA).eq(x.beta).all()
    return x, l
