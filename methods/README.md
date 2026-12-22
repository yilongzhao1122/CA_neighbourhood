# Analysis code in manuscript order

The seven folders follow the Methods of *Recurrent flanking gene arrangements of microbial carbonic anhydrases*. Open each folder for the scripts to read first, their inputs and their role in the analysis.

1. [Genome catalogue compilation and curation](01_catalogue)
2. [Class-specific CA screening and benchmarking](02_screening)
3. [Clustering, habitat diversity and phylogenetics](03_phylogeny)
4. [Testing for enriched arrangements in MAG gene neighbourhoods](04_neighbourhoods)
5. [Annotation, replication and sensitivity analyses](05_sensitivity)
6. [Validation and reverse searches in complete genomes](06_isolates)
7. [Statistical analysis, software and reproducibility](07_statistics)

The folders group sources by scientific purpose. They do not define a batch execution order. In particular, screening revisions used inputs from earlier runs, the phylogenies used previously selected domains, and the isolate analyses read frozen MAG dictionaries. The primary MAG tests are in [matched.py](04_neighbourhoods/mag_v4/matched.py). For figures, see the [figure index](../README.md#figure-index).

## Data-free checks

From the repository root on Linux, use Python with NumPy, SciPy and psutil. Keep Python assertions enabled.

```bash
python methods/stage.py --list
python methods/04_neighbourhoods/reference/test_reference.py
python methods/check.py
```

The standalone reference tests require only the Python standard library. The last command includes these tests, compares the MAG likelihood against the reference calculation on simulated matched sets and checks the isolate implementation on the same synthetic cases as the MAG implementation. It does not run a genome search.

## Source layout and private inputs

The working scripts shared directories on the analysis server. For example, all folders called `mag_v4` contributed to the same `bin` directory. [stage.py](stage.py) restores those directories without running the scripts. It places standalone reanalyses under `local/`. Use a new work directory outside the checkout. The following example stages the self-contained reference tests.

```bash
python methods/stage.py --only 04_neighbourhoods/reference/test_reference.py --only 04_neighbourhoods/reference/reference.py --out ../ca_reference
python ../ca_reference/model_review_parallel/CA_context_v4/CA_context_v4/scripts/test_reference.py
```

For the complete source tree, generate a local configuration and fill in its `values` from the corresponding private releases. The `locations` list points to every occurrence. Values are strings. Limit both commands with the same repeated `--only` arguments to stage a subset. Dependencies are not automatically selected.

```bash
python methods/stage.py --template ../ca_private.json
# Populate the local template before the next command.
python methods/stage.py --config ../ca_private.json --out ../ca_run/20_redirect_v1
```

| Field | Local source |
| --- | --- |
| WORK, PARENT | Assigned automatically from the destination and its parent. Use the final directory name shown above for the complete tree. |
| CATALOGUE, BATCHES, PROFILE | Catalogue release root, original run records and catalogue audit directory |
| REFERENCES | Directory containing the reference, assay and screening releases |
| ENVIRONMENTS, CLINKER_ENVIRONMENTS | Roots of local tool environments. Preserve the environment subdirectories used by each script. |
| MAG, LOCUS, ACCESSION | Genome, query or accession identifiers for individual checks |
| PATTERN, FAMILY, FEATURE | Integer keys for study-specific examples from the matching frozen dictionaries |
| SHA256 | Digests of the corresponding private inputs used by the original assertions |

A field such as `__CA_PATTERN_001__` denotes a local value. The same token has the same meaning across files. Paths must be absolute, without spaces. Do not run scripts containing unresolved tokens. The configuration supplies identifiers and paths only. The separate input files, tool installations, stage receipts, archived database releases and software environments must also be available. Work on disposable copies. Some scripts change directory or write results as soon as they are imported. Server launch helpers assume the original CPU allocation and state files.

## Scope of the release

This collection contains recovered analysis sources and two utilities for layout and testing. It omits study data, sequences, alignments, trees, output tables, logs, binaries and private configuration. The code retains methodological constants, reference model names, literature identifiers and expected counts in integrity checks. A reference protein formerly inlined in one script is read from a local FASTA file. The source templates use portable location tokens, and the reverse search has a compiler compatibility edit detailed in [section 6](06_isolates).

The original catalogue production jobs, some external tools and private input registries were outside the recovered source set. The archive supports inspection of the analysis and selective reruns with the corresponding inputs. No end-to-end rerun from raw assemblies is claimed. Changes to source text also change file hashes. Historical source receipts apply to the archived originals. Do not disable input checks to work around mismatched releases.
