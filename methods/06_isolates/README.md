# Validation and reverse searches in complete genomes

The [server scripts](isolate_v4) come from the complete-genome review archive. The [reanalysis](reanalysis) and [paired-region checks](paired_regions/prepare.py) come from the downstream manuscript work.

1. [Inventory](isolate_v4/inventory.py), [eligibility](isolate_v4/eligibility.py) and [selection evidence](isolate_v4/evidence.py) separate assembly status, isolation evidence and subsequent eligibility.
2. [Parsing](isolate_v4/parse.py), [candidate centres](isolate_v4/centers.py), [homology calibration](isolate_v4/fit_homology.py) and [forward matching](isolate_v4/arrange.cpp) require the assembly files, protein models and MAG family dictionary.
3. [Statistical tests](isolate_v4/tests.py), [likelihood](isolate_v4/likelihood.py) and [enrichment checks](reanalysis/check_enrichment.py) distinguish recurrence from evidence of enrichment.
4. [Functional markers](isolate_v4/functional.py), [template construction](isolate_v4/templates.py), [reverse scanning](isolate_v4/reverse.py) and [summaries](isolate_v4/reverse_stats.py) support searches starting from the surrounding genes. The final manuscript summaries and chromosome comparisons used separate [preparation code](paired_regions/prepare.py) with local tables and a protein FASTA.

**Compiler compatibility.** [reverse_build.py](isolate_v4/reverse_build.py) combines [arrange.cpp](isolate_v4/arrange.cpp) and [score.inc](isolate_v4/score.inc). The global vector `ref` was renamed to `template_rows` in the include and the archived [reverse.cpp](isolate_v4/reverse.cpp) to avoid ambiguity with `std::ref`. The generated source matches the corrected copy byte for byte. The scoring expressions were unchanged.
