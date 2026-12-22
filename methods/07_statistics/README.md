# Statistical analysis, software and reproducibility

[probability.py](mag_v4/probability.py) implements conditional probabilities, effect estimates and bounds. Compare it with the [independent reference](../04_neighbourhoods/reference/reference.py) and [isolate implementation](../06_isolates/isolate_v4/likelihood.py). The primary multiplicity correction is applied in [matched.py](../04_neighbourhoods/mag_v4/matched.py). [validate.py](mag_v4/validate.py) addresses held-out hypotheses. The shared v4 environment and reader utilities live here to keep imports together when staged.

The [Methods evidence check](methods_checks/verify.py) and [supplementary table check](table_checks/verify.py) use separate sets of local tables. Place each staged script beside its corresponding evidence package. These are checks on supplied exports. They cannot reconstruct missing alignments or per-window associations.

The manuscript reports Python 3.13.13, DuckDB 1.4.2, NumPy 2.2.6, SciPy 1.15.3, pandas 2.2.3 and Biopython 1.85 for the core analyses. Individual steps also use psutil, pyhmmer, requests, tmtools and other local tools. Compiled components use GNU C++, with OpenMP or Zstandard where indicated by the corresponding build command. The original tasks used several environments. The root plotting requirements cover the figures only.

For an input-free check run `python methods/check.py` from the repository root. For the staging rules and known gaps see the [Methods guide](../README.md).
