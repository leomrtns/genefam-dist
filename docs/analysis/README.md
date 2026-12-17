<!--
Copyright (C) 2026 Leonardo de Oliveira Martins
SPDX-License-Identifier: MIT
-->

# Analysis reports

These reports describe the exploratory analyses recorded in this repository. Each study directory contains its inputs, scripts, results, and replay instructions. The reported values come from the archived runs, with the software revision recorded for each run.

| Study | Inputs | Outputs |
| --- | --- | --- |
| [IQ-TREE branch-length pilot](branch_lengths/README.md) | 54 Lactobacillales alignments and inferred gene trees, plus fitted and permuted references | Pair support, distance scores, run logs, and a paired-score figure |
| [Missing-taxa simulation](missing_taxa/README.md) | 162 complete simulated gene trees, exact taxon masks, and reference panels | Coverage, discrimination and rank-recovery tables, and figures |
| [FoldMason guide-tree pilots](guide_tree_pilot/README.md) | 1,305 Lactobacillales and 1,138 Enterobacterales guide trees | Family profiles, reference panels, topology scores, PCA coordinates, and a figure for each order |
| [Synthetic reference-panel pilot](synthetic_pilot/README.md) | 60 coalescent gene trees, reference panels, and fixed-topology length controls | Score tables and a figure, plus smaller SimPhy and reference-fitting checks |

## Lactobacillales with estimated branch lengths

IQ-TREE fitted 54 gene trees from OMA amino-acid alignments with the LG+G4 model and a fast topology search. The analysis used 30 gene families to estimate three neighbour-joining reference trees on the same 16 OMA species codes. The estimate pools normalized minimum cross-copy path distances over the training families, records support for each species pair, and clips negative fitted branch lengths to zero. The comparison panel permutes species labels while preserving the shapes and branch lengths of those three reference trees.

The remaining 24 gene families were held out of reference fitting. For each metric, the table gives the median across families of the smallest distance to a tree in each panel. Patristic RMS includes all 24 families. Weighted RF and Kuhner–Felsenstein scores use the 12 single-copy families in this archived run.

| Normalized score | Median best inferred | Median best permuted | Smaller with the inferred panel |
| --- | ---: | ---: | ---: |
| Patristic RMS | 0.179 | 0.966 | 24 of 24 |
| Weighted RF | 0.374 | 1.759 | 12 of 12 |
| Kuhner–Felsenstein | 0.155 | 0.593 | 12 of 12 |

The results measure agreement with training-derived reference trees for a high-coverage Lactobacillales subset. The label permutation changes the arrangement of species relative to both the topology and the lengths, so it tests their combined contribution. A separate fixed-topology control below isolates length variation.

![Paired normalized scores for each held-out family, comparing the inferred and permuted reference panels](branch_lengths/results/panel-comparison.png)

[Input alignments](branch_lengths/alignments/) · [Inferred gene trees](branch_lengths/gene_trees/) · [Reference trees](branch_lengths/results/inferred_references.nwk) · [Scores](branch_lengths/results/scores.tsv) · [Complete IQ-TREE run](branch_lengths/results/iqtree_run.tar.xz) · [Figure PDF](branch_lengths/results/panel-comparison.pdf)

## Missing taxa and reference quality

The simulation generated 162 gene trees on 24 species in three batches. Each batch includes three generating histories. Independent masks retain 18, 12, 8, or 6 species per gene tree. Direct Robinson–Foulds (RF) uses the species shared by each pair. A spectrum instead represents each gene tree by its distance to every tree in a full reference panel, retaining all species observed in that gene. The mixed panel includes the generating topologies and nearby trees alongside distant trees. The distant panel uses only distant references.

At eight retained species per gene, direct RF had enough overlap to compare 22.2% of pairs at a cutoff of four shared species. The full-reference spectra supplied scores for every pair. The AUC values below use the same pairs eligible for direct RF and measure how often a pair from the same history is closer than a pair from different histories.

| Method | Median same-history AUC |
| --- | ---: |
| Direct RF | 0.734 |
| RF spectrum with the full mixed panel | 0.978 |
| RF spectrum with the mixed panel projected to the pair's overlap | 0.730 |
| RF spectrum with the full distant panel | 0.561 |

Reference completeness determines which comparisons are available. Reference quality helps determine how informative those comparisons are. The mixed panel had access to the known generating histories. The study also reports common masks, stricter overlap cutoffs, and agreement with complete-data RF ranks.

![Simulation results for coverage and discrimination across the taxon-mask conditions](missing_taxa/results/missing_taxa.png)

[Simulation inputs and masks](missing_taxa/results/) · [Replicate results](missing_taxa/results/replicates.tsv) · [Summary table](missing_taxa/results/summary.tsv) · [Figure PDF](missing_taxa/results/missing_taxa.pdf)

## OMA FoldMason guide trees

These pilots use the supplied `.nw` guide topologies. The Lactobacillales archive manifest identifies them as FoldMason outputs. The Enterobacterales files match the aligner's naming and output layout. The guides carry no non-stem branch lengths. The [branch-length pilot](branch_lengths/README.md) instead starts from amino-acid alignments and estimates gene trees with IQ-TREE.

For each order the pilot retained families with one copy of each of 12 frequently represented species codes, then pruned the trees to those codes. Twelve families supplied the reference guide trees. The remaining families were scored against those references and a matched panel with permuted species labels. Each PCA uses the six raw topology scores per reference after standardizing the nonconstant columns.

| Order | Input guide trees | Families evaluated | Lower mean RF to empirical guides |
| --- | ---: | ---: | ---: |
| Lactobacillales | 1,305 | 427 | 421 of 427 |
| Enterobacterales | 1,138 | 562 | 384 of 562 |

These contrasts describe shared structure within the selected guide trees. They support exploratory PCA on the selected families. Reference histories inferred independently of the guide trees would provide a stronger biological comparison. Randomized PCA can change the exact Enterobacterales coordinates slightly on replay. The original figure and exact topology scores are archived.

![Lactobacillales guide-tree PCA and paired RF contrast](guide_tree_pilot/results/lactobacillales/guide-tree-pilot.png)

![Enterobacterales guide-tree PCA and paired RF contrast](guide_tree_pilot/results/enterobacterales/guide-tree-pilot.png)

[Lactobacillales Newick archive](guide_tree_pilot/inputs/lactobacillales_structalign_only.txz) · [Enterobacterales Newick archive](guide_tree_pilot/inputs/enterobacterales_newick_only.txz) · [Lactobacillales output tables](guide_tree_pilot/results/lactobacillales/) · [Enterobacterales output tables](guide_tree_pilot/results/enterobacterales/)

## Synthetic reference panels and length controls

The original pilot simulated 60 gene trees from three generating topologies. Both the mixed and distant-only panels separated the generating histories in this controlled setting. Median normalized RF was 0.00 to the matching generating tree, 0.11 to a one-interchange neighbour, and 0.89 to the closest of 12 distant references. The 40-tree fixed-topology control varies relative branch lengths while keeping every split. Each length-aware metric identified the matching profile for all 40 trees, while both profiles gave the same topology scores. The missing-taxa study also stores its own [fixed-topology control](missing_taxa/branch_length_control_results/).

The synthetic archive includes two smaller checks. SimPhy generated gene, locus, and species trees under duplication, loss, and transfer. A separate `gf_find_best_trees` run used 14 training gene trees to fit candidate reference topologies and scored six held-out families. Its patristic output recovered the generating topology as one of two unrooted candidates in that run.

![Synthetic reference-panel and branch-length-control figure](synthetic_pilot/pilot-results/synthetic_pilot.png)

[Simulated gene trees](synthetic_pilot/pilot-results/simulated_genes.nwk) · [Spectra and figures](synthetic_pilot/pilot-results/) · [SimPhy files](synthetic_pilot/simphy-demo/) · [Reference-fitting files](synthetic_pilot/reference-fit/)

## Replaying and extending the studies

Use the software revision, inputs, and commands in the individual study pages to replay the recorded analyses. For new analyses, the [tutorial](../tutorial.md) and [API reference](../api.md) document the current Curupixá-backed package. In particular, the current API offers optional zero-length reference-tip expansion for weighted RF and Kuhner–Felsenstein on mapped multicopy families. The archived IQ-TREE pilot used those scores on its single-copy subset.

For a new reference-panel comparison, split families before fitting references, use the same held-out families and taxon masks across panels, and report both score availability and discrimination. Candidate panels can use guenomu posterior topologies, bootstrap gene samples fitted with `super_distance`, or independently estimated marker trees. For length-aware scores, fit branch lengths on a comparable scale. The historical `gf_find_best_trees` reference step uses edge-count distances, so its topology outputs need a separate length-estimation step.

To refine a panel iteratively, score training families, group them, and estimate a new reference candidate within each group. Record the number of families supporting each species pair and use a stated rule for distances with missing support. Retain distinct supported topologies, for example by measuring RF spacing across the candidates. Compare equally sized informed, random, and mixed panels using the same scaling and validation families. Reserve the final test families from all fitting and panel selection. The [technical report](../technical-report.md) describes shared-taxon projection and normalization.
