# BiomeMAG carbonic anhydrase neighbourhoods

Analysis and plotting code for *Recurrent flanking gene arrangements of microbial carbonic anhydrases*.

**Code only.** Input tables, sequences, tree files, molecular coordinates, intermediate graphics and finished figures are excluded. Rendering requires local copies of the inputs. The listing and tests below work without study data.

## Analysis code

The [Methods guide](methods/README.md) follows the manuscript from genome selection to independent checks. It distinguishes the production analysis, earlier screening rounds and manuscript-level checks. The repository contains a source archive with private inputs removed. Some steps require upstream releases or separate software installations.

| Methods | Source |
| --- | --- |
| Genome catalogue compilation and curation | [Quality, habitat and representative selection](methods/01_catalogue) |
| Class-specific CA screening and benchmarking | [Profiles, reference competition and holdout tests](methods/02_screening) |
| Clustering, habitat diversity and phylogenetics | [Protein clusters, richness, host and CA trees](methods/03_phylogeny) |
| Testing for enriched arrangements in MAG gene neighbourhoods | [Matched sampling, enumeration and conditional tests](methods/04_neighbourhoods) |
| Annotation, replication and sensitivity analyses | [Functional assignments, validation and robustness](methods/05_sensitivity) |
| Validation and reverse searches in complete genomes | [Isolate selection, forward and reverse searches](methods/06_isolates) |
| Statistical analysis, software and reproducibility | [Probability calculations and consistency checks](methods/07_statistics) |

## Figure index

The figure numbers follow the manuscript. Start with [render.py](render.py) for the ordered list of final panels and [scripts/inputs.py](scripts/inputs.py) for the local file manifest.

| Figure | What is plotted | Code |
| --- | --- | --- |
| Fig. 1 | Catalogue selection, map, habitat counts, assembly quality and CDS distributions | [Catalogue](figures/01_catalogue/plot.py) |
| Fig. 2 | Candidate counts and detection, exact habitat intersections, accumulation curves and host trees | [Layout and detection](figures/02_diversity/plot.py) · [Intersections and richness](figures/02_diversity/diversity.py) |
| Fig. 3 | Nine domain trees, multi-phylum terminal groups and taxonomic concentration | [Phylogeny](figures/03_phylogeny/plot.py) |
| Fig. 4 | Tested and enriched arrangements, genus coverage, examples and flanking families without assignments | [Neighbourhoods](figures/04_neighbourhoods/plot.py) |
| Fig. 5 | Isolate recurrence, local and distal candidates, paired chromosome regions | [Isolates](figures/05_isolates/plot.py) |
| Supplementary Fig. 1 | Assembly filtering and joint rRNA gene detection | [Catalogue](figures/01_catalogue/plot.py) |
| Supplementary Fig. 2 | Sequence logos, structure views and access-path profiles | [Assembly](figures/S02_structures/FigGeometry.py) · [Drawing functions](figures/S02_structures/draw.py) |
| Supplementary Fig. 3 | Expected richness and intersections at equal sampling depth | [Diversity](figures/02_diversity/diversity.py) |
| Supplementary Fig. 4 | Fritz and Purvis’s D by domain and quality set | [Phylogeny](figures/03_phylogeny/plot.py) |
| Supplementary Fig. 5 | Masked tree, nearest-reference distances and phyla per terminal group | [Phylogeny](figures/03_phylogeny/plot.py) |
| Supplementary Fig. 6 | CsoSCA neighbourhoods and host tree | [Neighbourhoods](figures/04_neighbourhoods/plot.py) |
| Supplementary Fig. 7 | IVD-like and AceK-like neighbourhoods | [Neighbourhoods](figures/04_neighbourhoods/plot.py) |
| Supplementary Fig. 8 | Distances between anchors and flanking genes | [Neighbourhoods](figures/04_neighbourhoods/plot.py) |
| Supplementary Fig. 9 | Frequency estimates after reference checks | [Neighbourhoods](figures/04_neighbourhoods/plot.py) |
| Supplementary Fig. 10 | Phosphate transport genes in aligned regions | [Neighbourhoods](figures/04_neighbourhoods/plot.py) |
| Supplementary Fig. 11 | Window, assembly and control sensitivity | [Neighbourhoods](figures/04_neighbourhoods/plot.py) |
| Supplementary Fig. 12 | Distances to CA candidates in isolate genomes | [Isolates](figures/05_isolates/plot.py) |

## Run

Use Python 3.12 on Linux and install Liberation Sans, including the bold and italic faces. If the fonts are outside the standard Linux paths, set the environment variable `LIBERATION_FONTS` to their directory and ensure that Matplotlib can find them. [requirements.txt](requirements.txt) records the environment tested for this plotting release. These versions describe the rendering environment only.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python render.py --list
python -m unittest discover -s tests
```

If you hold the seven source archives listed in [the input guide](INPUTS.md), keep them outside the repository. Alternatively, provide the extracted files at the relative paths in the manifest and skip the first command.

```bash
python scripts/prepare_inputs.py --archives ../archives --inputs ../inputs
python render.py --inputs ../inputs --check
python render.py --inputs ../inputs --out ../figures
```

To reproduce a subset, select the manuscript identifiers. Modules can generate several panels in one pass. Only requested PDFs are exported.

```bash
python render.py --inputs ../inputs --only F2 S3 --out ../diversity
```

The driver writes one PDF per figure under `main/` and `supplementary/`. It works on temporary copies, checks that every requested PDF is a readable, non-empty page and stops if a destination file already exists. The driver does not run genome searches or infer new trees.

## Source history and limits

Several final panels were assembled from vector layers. The archived plotting sources and the final manuscript artwork came from different revisions. [INPUTS.md](INPUTS.md) distinguishes adapted scripts, reconstructed layouts and retained layers. A successful build confirms that the code renders the supplied inputs. It does not establish a pixel-for-pixel match to every manuscript panel.

The [upstream](upstream) directory contains earlier component scripts, including tree drawing and PyMOL views. These use separate inputs. Use the top-level driver for manuscript numbering.
