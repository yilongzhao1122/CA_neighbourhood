# Testing for enriched arrangements in MAG gene neighbourhoods

1. [Window inputs](anchor_v31) and the v4 [ORF](mag_v4/orfs.py), [extraction](mag_v4/extract.py) and [design](mag_v4/design.py) scripts define the eligible windows and matched controls. [Overlap handling](reference/overlap.py) is shared with the sampling code.
2. [Clustering](mag_v4/cluster.py) assigns protein families before functional annotation. [Enumeration](mag_v4/enumerate.cpp) and [ordered patterns](mag_v4/order.cpp) encode candidate arrangements. The broader archive includes additional tests beyond the primary fixed arrangements.
3. [matched.py](mag_v4/matched.py) constructs the class-level matched tests and computes adjusted probabilities. [fixedbook.py](mag_v4/fixedbook.py) assembles the corresponding fixed-pattern records. [recount_all.py](mag_v4/recount_all.py) provides a separate reconstruction check.

For a set with one anchor, *m* controls and *k* positives, the conditional probability of an anchor hit is *k* / (*m* + 1). The [reference implementation](reference/reference.py) computes the exact upper tail across informative sets. The primary analysis uses the BY-adjusted field for the fixed family. Earlier [v3.1 statistics](anchor_v31/stats.py) and [historical code](historical) have different test families. Use the v4 implementation for manuscript inference.

Inputs include the selected MAG and anchor releases, ordered ORFs, protein sequences and matching dictionaries. The reference tests run without these inputs. Pattern identifiers are specific to a frozen dictionary and cannot be joined across unrelated clustering runs.
