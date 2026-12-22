"""Check published counts from the human-readable isolate and alignment tables."""
import csv
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median

folder = Path(__file__).resolve().parent / "data"

def read(stem):
    with (folder / (stem + ".tsv")).open(encoding="utf-8") as src:
        return list(csv.DictReader(src, delimiter="\t"))
def check_totals():
    fixed = read("fixed_arrangements")
    for col,total in [("MAG_tests_carried_forward",27999),("at_least_one_match",9076),
                      ("informative_tests",7882),("BY_significant",1567)]:
        assert sum(int(r[col]) for r in fixed) == total
    selected = read("selected_arrangements")
    assert len(selected) == 6
    for r in selected:
        assert (float(r["BY_q"]) <= .05) == (r["BY_significant"] == "True")
    print("Supplementary Note 4: all fixed-arrangement totals and six BY decisions agree.")

def check_correction():
    import gzip
    import numpy as np
    with gzip.open(folder / "BY_inputs.tsv.gz", "rt", encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    n = len(rows)
    assert n == 239327
    fixed = np.array([r["fixed_arrangement"] == "true" for r in rows])
    positive = np.array([int(r["isolate_hits"] or 0) > 0 for r in rows])
    observed = np.array([bool(r["ln_p"]) for r in rows])
    lost = np.array([r["background_hits_lost"] == "true" for r in rows])
    # Keep untestable entries in the multiplicity denominator with P = 1.
    log_p = np.array([float(r["ln_p"] or 0) for r in rows])
    reference = np.array([float(r["reported_BY_q"] or 1) for r in rows])
    index = np.argsort(log_p)
    rank = np.arange(1, n+1, dtype=float)
    adjusted = log_p[index] + np.log(n / rank) + np.log(np.sum(1 / rank))
    q = np.empty(n)
    q[index] = np.exp(np.minimum(0, np.minimum.accumulate(adjusted[::-1])[::-1]))
    assert np.allclose(q[observed], reference[observed], atol=0, rtol=1e-10)
    assert fixed.sum() == 27999 and (fixed & positive).sum() == 9076
    assert (fixed & observed).sum() == 7882
    significant = fixed & (q <= .05)
    assert significant.sum() == 1567 and (significant & lost).sum() == 421
    for row in read("fixed_arrangements"):
        group = np.array([r["anchor_group"] == row["stratum"] for r in rows])
        assert (significant & group).sum() == int(row["BY_significant"])
    print("BY adjustment: 239,327 entries reproduce 1,567 significant fixed arrangements.")

if __name__=='__main__':
    check_totals()
    check_correction()
