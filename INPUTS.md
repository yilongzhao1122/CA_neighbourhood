# Local inputs and panel provenance

## Source archives

The keys in [scripts/inputs.py](scripts/inputs.py) are relative to the directory passed to `--inputs`. Each value specifies an archive and the exact member to copy. [prepare_inputs.py](scripts/prepare_inputs.py) reads only named members. It never runs archived scripts. Repeated assets are copied into each module that uses them.

| Local archive | Components used by the driver |
| --- | --- |
| BiomeMAG_Section1_SourceData.zip | Catalogue and CDS tables, quality and rRNA summaries, plotting samples, habitat labels and earlier vector layers |
| BiomeMAG_Fig2_Source.zip | Screening counts, habitat summaries and the species-tree layer |
| BiomeMAG_Section2_SourceData.zip | MAG counts by protein cluster and habitat, masked nearest-reference distances |
| BiomeMAG_Section2_Figure_Source_Aligned.zip | Tree plates, screening summaries, terminal-group records, phylogenetic statistics and motif frequencies |
| BiomeMAG_Section3_Source_v12.zip | Arrangement statistics, source regions, ORF links, host tree and sensitivity tables |
| BiomeMAG_Section4_Complete_v19.zip | Isolate counts, marker locations, paired feature records and amino acid comparisons |
| BiomeMAG_FigS5_CAVER_Source.zip | Structure images, annotation coordinates and tunnel profiles used in Supplementary Fig. 2 |

The archive names reflect the source history. The final figure IDs come from [render.py](render.py). Use only local, trusted inputs. Keep structural coordinates, reference sequences, accessions, individual records, rendered plots and manuscripts outside version control.

## How the figures are built

- **Fig. 1 and Supplementary Fig. 1.** The source update script checks the catalogue against the CDS table, uses the saved sample for Fig. 1d and retains the vector base for the other panels. Representative counts in Fig. 1f and rRNA annotations in Supplementary Fig. 1b come from local records. The panel update uses the original vector object structure, so resaving the input PDF in an editor can break the update.
- **Fig. 2 and Supplementary Fig. 3.** The code adapts the count and detection panels, incorporates the host-tree layer and reconstructs the intersections and richness curves from per-cluster MAG counts. The full-catalogue curve includes unclassified MAGs. Intersections use only the four named habitats. For a cluster present in k of N MAGs, its probability of detection after sampling n MAGs is one minus the ratio of the binomial coefficients C(N−k,n) and C(N,n). For each exact set of habitats the code multiplies detection probabilities inside that set and absence probabilities outside it, then sums over clusters.
- **Fig. 3 and Supplementary Figs. 4 and 5.** The nine domain trees and masked tree use clipped vector panels. The code draws the summaries from the terminal-group and distance tables and computes D from the supplied observed, Brownian and permuted statistics. Supplementary Fig. 5b plots distance to the nearest η reference minus distance to the nearest α reference. The dot layout is deterministic.
- **Fig. 4 and Supplementary Figs. 6–11.** The last editable source for this set predates the final split into individual PDFs. The current code adapts the earlier layout and reconstructs the summary bars, evidence matrices, phosphate-region alignment and sensitivity panels. A family without a linked MAG has unknown coverage. Missing taxonomic assignments are indicated separately. Supplementary Figs. 6 and 7 use ORF ranks and Supplementary Fig. 10 uses physical coordinates. Earlier source identifiers in table names do not define the publication order.
- **Fig. 5 and Supplementary Fig. 12.** The code adapts the isolate drawing script to read precomputed source tables directly. It uses saved marker counts, chromosome features and pairwise identities.
- **Supplementary Fig. 2.** The sequence logos use tabulated frequencies. The composite uses existing structure images and CAVER profiles. It does not rerun tunnel detection.

## Optional component scripts

These scripts preserve earlier drawing routines for layers that were subsequently incorporated or rearranged. The final driver uses the archived layers and does not substitute the output of these commands. Use a separate working copy of each subdirectory. The names used by these component scripts predate the final figure numbering.

| Working copy | Local assets and invocation |
| --- | --- |
| [01_catalogue](upstream/01_catalogue) | Place `tables/` and `refs/` from the Habitat directory of MAGdb_CA_Habitat_Source.zip beside `scripts/`. Run `FIG_FORMATS=pdf python scripts/figures.py`. Source a is the map, source b is the selection diagram. They appear as Fig. 1b and 1a, respectively. |
| [01_cds](upstream/01_cds) | Place `data/` from BiomeMAG_S1ef_Distributions.zip beside the script. Run `python plot.py`. The ridge plot is the relevant CDS distribution. |
| [02_03_trees](upstream/02_03_trees) | Place `data/`, `trees/` and `protein/` from CA_Terminology in CA_Results_2_Terminology_Source.zip beside `code/`. Run `python code/plots.py`, `python code/protein_plots.py` and `python code/masked_tree.py` for the host, domain and masked tree components. |
| [S02_pymol](upstream/S02_pymol) | Use a separate PyMOL environment. The view script was tested with pymol-open-source 3.2.0a0.post5859. From the CAVER source archive, copy the four PDB files and `output/` beside `view.py`. Run `python view.py 1000 1G5C 3VQJ 1QRM 9QEV` in that working copy. This writes local images, scene files and label coordinates. |

Do not commit the working copies. The repository includes the plotting logic only.
