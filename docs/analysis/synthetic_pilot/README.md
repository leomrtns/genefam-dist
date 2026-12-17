<!--
Copyright (C) 2026 Leonardo de Oliveira Martins
SPDX-License-Identifier: MIT
-->

# Synthetic tree-spectrum pilot

This archive preserves the 60-family coalescent experiment, a fixed-topology branch-length control, and two smaller checks using SimPhy and `gf_find_best_trees`. These experiments ran on Linux with Python 3.12.14 and genefam-dist commit `fb07e72c397f313ef1ddbf93375fe211b539da94`, which predates the Curupixá migration. The inputs, scores, and original figures are included. [Historical genefam-dist revision](https://github.com/leomrtns/genefam-dist/tree/fb07e72c397f313ef1ddbf93375fe211b539da94)

## Coalescent experiment

The script draws 20 contained-coalescent gene trees from each of three 12-species generating histories, with Python random seed `61251`. Each gene tree has one tip per species. The two 18-tree reference panels share a subset of distant trees. The mixed panel contains three known generating topologies, one deterministic nearest-neighbour interchange per topology, and 12 distant references. The second panel contains 18 distant references. Distant trees are separate seeded `generate_references(..., count=1)` draws with unrooted uniqueness and normalized RF of at least 0.5 from each generating topology. Both panels use unit-length unrooted edges, with two half-length edges at the artificial root. The generating histories appear explicitly in the script. [Simulation script](synthetic_pilot.py)

The RF spectra separated the three generating histories in both panels. Median normalized RF to the matching generating tree, its one-interchange neighbour, and the closest of 12 distant references was 0.00, 0.11, and 0.89, respectively. The matching generating tree attained the minimum RF among all 18 mixed references for each of the 60 simulated genes, counting ties. Four-fold stratified logistic regression with within-fold feature scaling reached 100% balanced accuracy on RF spectra with either panel. The two PCA panels use separate axes, and some gene trees have identical spectra. The easily separated generating histories make this a feasibility check. The classification result alone gives little evidence that the distant reference panel estimates a species history well. [Original figure](pilot-results/synthetic_pilot.pdf) · [Metrics](pilot-results/summary.json)

The length control adds 20 perturbed input trees from each of two relative-length profiles on one fixed topology. It varies overall scale and adds per-edge noise. Topology-only scores remain zero and their classification accuracy is 50%. Normalized patristic RMS, weighted RF, and Kuhner–Felsenstein scores each distinguish the two profiles in this example. [Length control trees](pilot-results/length_control_genes.nwk) · [Length control references](pilot-results/length_control_references.nwk)

The two spectrum TSVs have one row per gene and `reference:metric` columns for the six legacy topology scores and the three length-aware scores. All scores are normalized. Reference indices follow the corresponding `.nwk` file order. Both the 60 input trees and the class labels follow the same row order. [Simulated genes](pilot-results/simulated_genes.nwk) · [Class labels](pilot-results/simulated_genes_labels.tsv) · [Mixed spectrum](pilot-results/mixed_spectra.tsv) · [Distant spectrum](pilot-results/decoy_only_spectra.tsv)

## SimPhy sanity check

SimPhy 1.0.2 generated two eight-species histories with five loci per history, using seed `61251` and the duplication, loss and transfer rate settings from the old notebook. Two gene trees contained fewer than four represented species and were filtered before calculating normalized distances. Seven of the eight retained trees contained more than one copy or individual for at least one species. The check scored the six original topology distances and mapped patristic RMS against both generating species trees. The archived numbered directories contain the original SimPhy gene, locus, and species Newicks and gene–locus and locus–species mappings. [Check script](simphy_check.py) · [Command](simphy-demo/simphy-demo.command) · [Summary](simphy-demo/summary.json) · [Scores](simphy-demo/spectra.tsv)

The historical notebook names a workstation-specific SimPhy executable under `/home/leo/Academic/` and writes to `/tmp/simphy`. The command below uses an explicitly supplied executable in an isolated replay directory instead. The original notebook simulated a larger study. This archive preserves the smaller sanity check. [Historical SimPhy notebook](https://github.com/leomrtns/genefam-dist/blob/fb07e72c397f313ef1ddbf93375fe211b539da94/notebooks/009.simphy_simulation.ipynb)

## Species-reference fit

Fourteen complete gene trees from the first coalescent history were supplied to `gf_find_best_trees`. The six other genes from that history were held out. The archive preserves each training Newick and its NEXUS wrapper. The C executable reads the `.nex` files with `SP001`–`SP012` labels. Its species-file parser skips single-character lines, so the one-letter gene labels were mapped explicitly. [Species list](reference-fit/species.txt) · [Training inputs](reference-fit/train/) · [Held-out inputs](reference-fit/test/)

The `patristic.tre` output contains two distinct unrooted candidates. One recovers the generating topology. On the six held-out genes, the median normalized RF to the closest of these two candidates is 0.111. Across all equal-sized pairs from the 18 distant references, the median of that statistic is 0.889, with range 0.667–1.000. The estimator uses patristic distances to propose tree topologies. This output has no fitted branch lengths. The earlier summary was computed after `patristic.tre` was written and before the stochastic distance-ratchet phase finished. The final `best_trees.tre` and estimator logs are also here. Replaying the scoring script on those completed files adds a `best_trees` section to the historical patristic summary. [Original summary](reference-fit/summary.json) · [Patristic candidates](reference-fit/patristic.tre) · [Ratchet candidates](reference-fit/best_trees.tre)

## Replay

Run these commands from the repository root. They copy the study into an isolated directory because the original scripts write next to themselves. The compiler and Python commands below are for Linux. A Python 3.12 interpreter and C compiler are required.

```sh
cd docs/analysis/synthetic_pilot
archive=$PWD
repository=$(git rev-parse --show-toplevel)
replay=$(mktemp -d)
cp -R "$archive/." "$replay/"
historical_commit=fb07e72c397f313ef1ddbf93375fe211b539da94
mkdir "$replay/historical-source"
git -C "$repository" archive "$historical_commit" |
  tar -xf - -C "$replay/historical-source"
python3.12 -m venv "$replay/venv"
replay_python="$replay/venv/bin/python"
CC=gcc "$replay_python" -m pip install "$replay/historical-source" -r "$replay/requirements.txt"
MPLCONFIGDIR="$replay/matplotlib-cache" "$replay_python" "$replay/synthetic_pilot.py"
"$replay_python" "$replay/simphy_check.py"
"$replay_python" "$replay/reference_fit_check.py"
```

The three checks above need no SimPhy executable or refitting to score the archived trees. To regenerate the SimPhy inputs, supply the `simphy_lnx64` executable from the official 1.0.2 release. The original release `SimPhy_1.0.2.tar.gz` had SHA-256 `7d6d927d0ba8b8cec02f3878ffa304b857e948ca5ec0452c29d58e441dc39805`. The executable may need its user execute bit set after extraction. [SimPhy 1.0.2 release](https://github.com/adamallo/SimPhy/releases/tag/v1.0.2)

```sh
simphy_exe=/absolute/path/to/SimPhy_1.0.2/bin/simphy_lnx64
mkdir "$replay/simphy-regeneration"
cd "$replay/simphy-regeneration"
"$simphy_exe" -cs 61251 -sb f:0.0000001 -ld f:0.0000005 -lb f:0.0000005 \
  -lt f:0.0000005 -sp f:10000 -su e:10000 -st f:1000000 -sg f:1 \
  -sl F:8 -ls 4 -o simphy-demo -si u:1,2 -rs 2 -rl F:5 -oc 1 -om 1
```

To rerun the optional C estimator, build the archived genefam-dist sources and run it on the copied NEXUS inputs. Its historical interface has no exposed random seed and may produce different candidates and scores. The example used 200 ratchet rounds. Scores computed from the original candidate trees remain reproducible without fitting again.

```sh
mkdir "$replay/standalone-build"
cd "$replay/standalone-build"
../historical-source/configure --disable-shared
make -j2
cd "$replay/reference-fit"
../standalone-build/src/gf_find_best_trees species.txt train/*.nex \
  > estimator.stdout 2> estimator.stderr
"$replay_python" "$replay/reference_fit_check.py"
```

## What matched on replay

The seeded coalescent input and reference Newicks, length-control trees, spectrum table contents, and summary statistics matched the archived run. The supplemental call to the legacy native SPR-neighbour generator uses its own unexposed random initialization, so its neighbour file and unique count can differ. Those neighbours are outside the scored panels. The archived and replayed figures rendered identically on this machine. Encoded PNG bytes and PDF timestamps can vary. The 34 original SimPhy tree and mapping files reproduced byte-for-byte using the recorded Linux executable and seed. The derived SimPhy table and the reported patristic reference-fit statistics also matched.

The archived spectrum TSVs use LF line endings. The SimPhy command record and estimator logs had trailing spaces trimmed. The scripts, figure files and other scientific artifacts are preserved as produced. The [pilot result notes](pilot-results/README.md) describe the archived experiment.
