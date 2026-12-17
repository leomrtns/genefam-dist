<!--
Copyright (C) 2026 Leonardo de Oliveira Martins
SPDX-License-Identifier: MIT
-->

# OMA guide-tree topology pilot

This pilot compares each held-out OMA HOG with two equal-size reference panels.
It uses the supplied FoldMason guide trees as topological inputs. The archive
contains the unchanged analysis script, the exact Newick inputs, and the original
plots, profiles, references, spectra, PCA coordinates, and summaries.

## Inputs and provenance

The species code is the first five characters of each unique tip label. The
Lactobacillales source archive labels the `.nw` members as guide trees in its
`structure-alignments.tsv` manifest. The repository's OMA aligner runs
FoldMason `structuremsa` on paired amino-acid and 3Di data and copies the `.nw`
output to the HOG's `alignments` folder. The Enterobacterales archive contains
the same output layout in a Newick-only export. The archives do not record the
exact OMA release, FoldMason version, or complete original command line.
[Alignment script at the analysis revision](https://github.com/leomrtns/genefam-dist/blob/fb07e72c397f313ef1ddbf93375fe211b539da94/scripts/align_oma_hogs.py)

| Source attachment | Newick members | Species codes | Families with multiple copies of a species |
| --- | ---: | ---: | ---: |
| `lactobacillales_structalign_only.txz` | 1,305 | 144 | 808 |
| `enterobacterales_newick_only.txz` | 1,138 | 224 | 739 |

The [compact input archives](inputs/) preserve each `.nw` member's path and
bytes. Both contain only `.nw` files, including the Lactobacillales archive
whose basename is retained for compatibility with the original report. The
[archive manifest](inputs/archives.tsv) records original attachment and compact
archive hashes. The [member manifest](inputs/members.tsv) lists each retained
path, HOG, size, and SHA-256. No input guide tree has any non-stem edge length.

## Design and results

For each order, choose the 12 species most frequently represented by a single
copy across HOGs. Retain families with one copy of each selected species and
project those families to the fixed panel. Shuffle them with seed `2026`, hold
out every family after the first 12, and use those first 12 guide trees as
references. Independently permute the species labels on each reference to make
a second panel with the same 12 tree shapes. The six raw topology scores yield
72 columns per panel. PCA uses the standardized nonconstant columns.

| Order | Held-out HOGs | Mean RF to empirical references | Mean RF to permuted references | Closer to empirical by mean RF |
| --- | ---: | ---: | ---: | ---: |
| Lactobacillales | 427 | 14.35 | 17.84 | 421 |
| Enterobacterales | 562 | 17.34 | 17.73 | 384 |

These comparisons show how the spectra and PCA change when the species labels
on the landmarks change. The empirical landmarks are selected HOG guide trees.
The fixed-species design selects a subset of families, especially in groups
with extensive paralogy or variable coverage. The results supply a topology
pilot for this subset. The separate [branch-length workflow](../branch_lengths/)
uses gene trees inferred from alignments, and the [missing-taxa simulation](../missing_taxa/)
tests variable coverage.

- [Lactobacillales figure](results/lactobacillales/guide-tree-pilot.png) and [tables](results/lactobacillales/)
- [Enterobacterales figure](results/enterobacterales/guide-tree-pilot.png) and [tables](results/enterobacterales/)

## Replay

Use Python 3.12 with Git, a C compiler, and Python development headers. The
requirements pin the original software commit `fb07e72` and the versions used
for the verification replay. Run these commands from the repository root.

```bash
cd docs/analysis/guide_tree_pilot
replay_work=$(mktemp -d)
python3.12 -m venv "$replay_work/venv"
. "$replay_work/venv/bin/activate"
python -m pip install -r requirements.txt
python replay.py "$replay_work/guide-tree-pilot"
```

`replay.py` verifies both archive and per-member checksums before reading the
trees, generates fresh plots and tables, and compares them with the originals.
The profiles, reference panels, and spectra matched byte-for-byte for both
datasets on the Linux verification run. The original Enterobacterales script
uses scikit-learn's automatically selected randomized PCA without a fixed PCA
seed. Its spectral tables are deterministic, while coordinates, explained
variance, and the rendered plot can vary slightly. The verifier aligns component
signs and checks PCA values within tolerance. Both archived PNGs are the
originals and can be verified along with the archived tables and script using
`sha256sum -c original.sha256`.
