<!--
Copyright (C) 2026 Leonardo de Oliveira Martins
SPDX-License-Identifier: MIT
-->

# Lactobacillales branch-length pilot

This study tests the length-aware API on gene trees inferred from real amino-acid alignments. The data are OMA HOGs aligned with FoldMason. IQ-TREE uses the amino-acid MSA to infer gene trees and estimate branch lengths by likelihood under LG+G4. We used its `-fast` option for a limited topology search suitable for a pilot.

## Data and family split

The archived source is `lactobacillales_structalign_only.txz`, SHA-256 `615d236a313f55d247f03d5d7b5edaa43eaed500e6a953d2b9d35207ac1253ce`. The supplied manifest identifies successful alignments. The exact upstream OMA release and FoldMason invocation are unavailable. [`families.tsv`](families.tsv) records each selected source member and its SHA-256, along with the hash of the processed alignment. The processed FASTAs in [`alignments/`](alignments/) are sufficient to rerun inference.

The first five characters of each tip label identify its OMA species code. The target cohort is the 16 most frequently represented codes across the archive after removing sequences with fewer than 20 standard amino-acid residues. Candidate HOGs retain every remaining copy from the target cohort, require 8 or more observed codes, at most 36 tips and at least 40 retained sites. Columns without a standard amino acid in the cohort are dropped. The selection uses seed `20261216` and places eight full-coverage HOGs in training to support reference estimation. The final split has 30 training HOGs and 24 disjoint test HOGs, including 12 single-copy and 12 multicopy tests. This frequency-based cohort and stratified sample are suitable for an API pilot. Broader taxonomic sampling is needed for an order-wide study.

## Reproduce

Run these commands from the repository root with Python 3.12, Git and a C compiler. They install treesignal at the revision used to generate the archived scores. Download the [IQ-TREE 2.4.0 release](https://github.com/iqtree/iqtree2/releases/tag/v2.4.0) for your platform. The Linux Intel archive used here has SHA-256 `49c58e26f192dd5e0045110cee0af151203dfa0bd79fa03d01fcfc3e44ca2f1b`. Put the executable on `PATH` or pass its full path.

```sh
cd docs/analysis/branch_lengths
replay=$(mktemp -d)
python3.12 -m venv "$replay/venv"
. "$replay/venv/bin/activate"
python -m pip install -r requirements.txt \
  'treesignal @ git+https://github.com/leomrtns/genefam-dist.git@fb07e72c397f313ef1ddbf93375fe211b539da94'
python infer.py infer --iqtree iqtree2 --output "$replay/gene_trees" --jobs 4
python score.py --trees "$replay/gene_trees" --output "$replay/scores"
python plot.py "$replay/scores/scores.tsv" "$replay/scores/panel-comparison.pdf"
```

Each inference uses the command `iqtree2 -s <alignment> -st AA -m LG+G4 -fast -T 1 --seed 20261216 --prefix <prefix>`. Rerun inference with a fresh output directory. Machine-specific floating-point or IQ-TREE search differences may affect exact Newick bytes. To repeat the analysis on the exact archived trees, pass `--trees gene_trees`. The source archive is optional for replay. To reproduce the alignment selection from it, use `python infer.py prepare --archive <archive> --output <new-directory>`.

## Reference estimation and evaluation

Each training HOG contributes a matrix of minimum cross-copy patristic distances on its observed species pairs. Divide each such matrix by its mean observed distance to reduce gene-specific rate effects. Average the available values for each pair across resampled training HOGs, then fit three neighbor-joining references on all 16 target codes. The scorer records pair support, training samples and permutations. It rejects bootstrap draws missing a species pair and clips negative fitted lengths to zero, recording the number of clipped edges. Label-permuted references preserve the inferred topologies' shapes and lengths and provide an equal-size control for the association between species labels and distances.

Compare each held-out HOG to the reference panels with normalized patristic RMS. For the single-copy subset, compare normalized weighted RF and Kuhner–Felsenstein distances as well. Each comparison retains all represented target taxa in the gene tree. The pooled reference lengths are relative distances. Raw values would mix scales. The test evaluates distance to training-derived hypotheses and their label permutations. An independently supported species-tree panel, repeated reference draws, matched metric ablations and external family annotations are needed for biological interpretation.

## Recorded pilot results

The three fitted references have distinct unrooted topologies, with all 120 species pairs represented in each fit. The least-supported pairs appeared in 21, 25 and 24 bootstrap draws out of 30. The NJ fits clipped six, five and two estimated edges. The 24 held-out trees have 8–16 species codes each. Their pairwise overlap ranges from 0 to 16, with a median of 15 species. Four of 276 pairs share fewer than five species. The high-coverage cohort makes the simulation with missing taxa a better test of low overlap than this pilot.

| Normalized distance | Median best inferred | Median best label-permuted | HOGs closer to inferred |
|---|---:|---:|---:|
| Patristic RMS | 0.179 | 0.966 | 24/24 |
| Weighted RF | 0.374 | 1.759 | 12/12 |
| Kuhner–Felsenstein | 0.155 | 0.593 | 12/12 |

The scores compare the closest reference in each three-tree panel per family. They are descriptive results for one split and permutation design. Species-label permutation tests the labelling of tree structure and edge lengths jointly. The [fixed-topology length simulation](../missing_taxa/branch_length_control_results/summary.json) isolates relative length variation.

The archived outputs include [inferred gene trees](gene_trees/), [reference panels, score tables and pair support](results/), the paired-score figure in [PDF](results/panel-comparison.pdf) and [PNG](results/panel-comparison.png), and [IQ-TREE warnings](gene_trees/iqtree_warnings.tsv). IQ-TREE flagged rare amino acids in some alignments and saturated pairwise distances in two HOGs. The original run kept those HOGs. Recheck the sensitivity to model, alignment quality and search effort for a manuscript-wide analysis.

The [complete IQ-TREE run archive](results/iqtree_run.tar.xz) contains 425 files from the recorded 54-family run, including the likelihood and model reports, logs, pairwise distances, starting and final trees, reduced alignments, and checkpoints. The final `.treefile` for each HOG matches the corresponding [archived Newick file](gene_trees/). The archive SHA-256 is `7a7d7822334c8b635c64ce6b77c01435a93c266803c8a161497558975ae307d1`.
