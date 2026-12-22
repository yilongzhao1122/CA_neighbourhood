# Genome catalogue compilation and curation

1. [Catalogue audit](catalogue_audit) traces source membership, released quality calls, redundancy and FASTA integrity. [03_redundancy_audit.py](catalogue_audit/03_redundancy_audit.py) covers the skani neighbour search.
2. [Source counts](source_counts), [metadata](metadata) and [habitats](habitat) reconcile source registers, exclusions, habitat labels and catalogue summaries. [CDS](cds) and [rRNA](rrna) checks use existing feature calls.
3. [s2_checkm2_release_reuse.py](representatives/s2_checkm2_release_reuse.py) combines measured skani edges at ANI ≥ 95% and coverage ≥ 30% in both directions with identical assembly checksums. [s2_taxonomy_ani_and_windows.py](representatives/s2_taxonomy_ani_and_windows.py) selects representatives in the quality-specific connected components. The graph uses available edges. It does not establish an exhaustive all-pairs ANI comparison.
4. [Representative and study mapping](representatives) also includes the release 226 taxonomy joins and study registration checks.

Sources include the MAGdb database profile, post-anchor replay and the manuscript catalogue, CDS and rRNA audits. These scripts require the released catalogue, run manifests, sample records and upstream quality and feature calls. The initial raw assembly acquisition, CheckM2 and two-round dRep production jobs were not recovered as a complete runnable pipeline.
