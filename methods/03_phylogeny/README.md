# Clustering, habitat diversity and phylogenetics

* **Protein clusters.** [Earlier cluster construction](../02_screening/profiles/cluster_s1_and_beta_tree.py), [window inputs](../02_screening/anchor_v3/window_inputs.py) and [subgroup reconciliation](anchor_v31/subgroups.py) preserve the distinction between identical full-length translations, protein clusters and domain copies. [Threshold analysis](pc_thresholds) addresses alternative cut-offs.
* **Habitat comparisons.** [Diversity](diversity/analysis.py) and [richness](richness/analyse.py) use the occurrence and habitat tables. The latter implements sampling without replacement.
* **CA domain trees.** Start with [domain extraction](mag_v4/domain.py) and [alignment and inference](mag_v4/ca_tree.py). Follow [EPA preparation](mag_v4/epa.py), [placement](mag_v4/place.py), [terminal groups](mag_v4/tree_terminal.py) and [reference dropout](mag_v4/reference_dropout.py). The sources specify the MAFFT, IQ-TREE and EPA-ng calls. Alternative analyses are retained separately.
* **Host trees.** [Host matching](host_trees), [host checks](host_audit) and [lineage analysis](lineages) use existing GTDB trees. [run_signal.sh](lineages/run_signal.sh) compiles [phylo_d.cpp](lineages/phylo_d.cpp) for the phylogenetic signal analysis. [Local host trees](mag_v4/host_local.py) address individual regions.

The v4 reader, lineage, richness and host-tree source packages require the corresponding protein, model, taxonomy and tree inputs. GTDB reference trees themselves were external inputs. This folder does not rebuild the GTDB database.
