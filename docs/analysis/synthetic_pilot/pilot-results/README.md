<!--
Copyright (C) 2026 Leonardo de Oliveira Martins
SPDX-License-Identifier: MIT
-->

# Synthetic tree-spectrum pilot

This pilot ran against `genefam-dist` commit `fb07e72` with Python 3.12.14, DendroPy 5.1.3, NumPy 2.3.5, scikit-learn 1.8.0 and Matplotlib 3.10.8. Use the workflow's [replay commands](../README.md#replay) to regenerate the results in an isolated directory.

- The first experiment samples 20 contained-coalescent gene trees from each of three fixed 12-species histories with random seed 61251. The panel with known references has the three generating topologies, one deterministic nearest-neighbour interchange from each, and 12 distant decoys. The equally sized decoy-only panel has 18 distant decoys. The decoys are independent positive-seed draws of `generate_references(..., count=1)`, filtered for unrooted uniqueness and normalized RF of at least 0.5 to all three generating topologies. Both panels use synthetic unit-length unrooted edges, including two half-length edges incident to the artificial root.
- Histories are visualized with separate two-component PCA fits to each panel’s RF spectra. Some loci have identical spectra and their points overlap. Classification uses all selected spectrum features, `StandardScaler`, logistic regression, and four stratified folds with the same seed. Classes are the known generating histories. The two PCA fits have different axes and scales.
- A separate control uses 20 noisy replicates of each of two branch-length profiles on one topology. All replicates have random overall scaling and independent edge noise. It checks that normalized length-aware scores respond to relative branch lengths while the topology-only scores stay zero.
- The native `lowlevel_randomise_trees_with_spr_string` check produces neighbours of a supplied starting tree. It emits topology without lengths and has no exposed seed. Its exact neighbours and unique count can vary independently of the reproducible core experiments.
- `summary.json` contains the numeric results. The spectrum TSV files contain one row per simulated family, normalized scores and reference indices. The reference Newick files preserve panel order. The panel comparisons and length control are demonstrations with known inputs.
