# genefam_dist

The main goal of *genefam_dist* is to describe the "tree signal" of a gene family, which is a vector of 'scores' describing how well
supported this gene family is by a set of reference species trees. You can download [here (PDF)](notebooks/Evolution2018_LeoMartinsPoster.pdf)
a low-resolution version of the poster presented at [Evolution 2018](https://www.evolutionmontpellier2018.org/).

The software is composed of a low-level C library to handle mul-trees, a Python module, and standalone programs using the library.
The Python module is called `treesignal` and is the standard way of creating tree signatures.
Its native API owns reusable C tree structures and requires neither DendroPy nor NumPy.
Those dependencies are optional for the historical `TreeSignal` class.
The standalone programs are described below.

The [Docsify documentation](docs/README.md) includes a [tutorial](docs/tutorial.md),
[API reference](docs/api.md), and [technical report](docs/technical-report.md).
The original notebooks and manuscript have been preserved in [`notebooks/`](notebooks).

`genefam_dist` builds on [Curupixá](https://github.com/leomrtns/curupixa) for tree comparison. It keeps its gene-family workflows and compatibility interfaces for historical analyses.

## Analyses for the manuscript

The [manuscript analysis archive](notebooks/ms001/reproducibility/README.md) contains the input gene trees, reference panels, analysis scripts, output tables, figures, and replay instructions for the exploratory studies accompanying [the manuscript](notebooks/ms001/phylosignal.pdf).

| Analysis | Study files | Figures |
| --- | --- | --- |
| Lactobacillales branch lengths estimated with IQ-TREE | [Alignments, inferred gene trees, and scores](notebooks/ms001/reproducibility/branch_lengths/README.md) | [Reference comparison (PDF)](notebooks/ms001/reproducibility/branch_lengths/results/panel-comparison.pdf) |
| Missing taxa in simulated gene families | [Simulated gene trees, taxon masks, and scores](notebooks/ms001/reproducibility/missing_taxa/README.md) | [Missing-taxa results (PDF)](notebooks/ms001/reproducibility/missing_taxa/results/missing_taxa.pdf) |
| Lactobacillales and Enterobacterales FoldMason guide trees | [Input Newick archives, spectra, and PCA](notebooks/ms001/reproducibility/guide_tree_pilot/README.md) | [Lactobacillales](notebooks/ms001/reproducibility/guide_tree_pilot/results/lactobacillales/guide-tree-pilot.png) · [Enterobacterales](notebooks/ms001/reproducibility/guide_tree_pilot/results/enterobacterales/guide-tree-pilot.png) |
| Synthetic reference-panel and branch-length pilot | [Simulated trees, spectra, and benchmark outputs](notebooks/ms001/reproducibility/synthetic_pilot/README.md) | [Synthetic pilot figure (PDF)](notebooks/ms001/reproducibility/synthetic_pilot/pilot-results/synthetic_pilot.pdf) |

## Installation

### Python package

The Python extension uses an installed Curupixá when CMake finds the required comparison APIs. Otherwise CMake fetches and links the current [Curupixá `main`](https://github.com/leomrtns/curupixa/tree/main) statically. Building from source requires Python 3.11 or later, a C17 compiler, and Python development headers. Pip provisions CMake in its isolated build environment. Git and network access to GitHub are needed for the source fetch.

Install from the repository root.

```console
python -m pip install .
```

For an offline build, install a compatible Curupixá and the Python build dependencies beforehand, then use `python -m pip install --no-build-isolation .`. Set `CMAKE_PREFIX_PATH` to the Curupixá prefix when it lives outside CMake's default search paths.

The reusable native API does not require DendroPy or NumPy:

```python
from treesignal import TreeSpace, from_tree_spaces

gene = TreeSpace("(((A,B),(C,D)),((E,F),(G,H)));")
species = TreeSpace(
    "(((A,B),(C,D)),((E,F),(G,H)));"
    "(((A,C),(B,D)),((E,G),(F,H)));",
    rooted=True,
)
distances = from_tree_spaces(gene, species)
```

### Branch lengths and a collection of gene families

For length-aware analysis, use the same Python interface for a reusable reference
panel, individual comparisons, and one inferred gene tree per file:

```python
from pathlib import Path
from treesignal import TreeSpace, TreeAnalysis, analyze_files, generate_references

references = TreeSpace(
    "((A:1,B:1):1,(C:1,D:1):1);"
    "((A:2,B:1):1,(C:1,D:1):1);",
    rooted=True,
)
analysis = TreeAnalysis(references)
scores = analysis.compare("((A:1,B:1):1,(C:1,D:1):1);")
# patristic matrix RMS, weighted RF (L1), and KF branch score (L2)
assert scores["wrf"] == (0.0, 1.0)

# Once gene-family trees have been inferred, one tree per file:
# analyze_files(sorted(Path("families").glob("*.nwk")), references,
#               output="signatures.tsv", normalize=True)
```

The equivalent file-based command is:

```console
python -m treesignal analyze --references references.nwk \
  --genes 'families/*.nwk' --metrics patristic wrf kf --output signatures.tsv
```

For paralogous families, supply a two-column `--mapping mapping.tsv` identifying each gene copy's species. Patristic RMS supports minimum or mean cross-copy distances. Add `--copy-expansion` to compare weighted RF or KF against a reference with zero-length tips for each mapped copy.
Both raw and explicitly normalized comparisons are available; see the
[distance definitions and limitations](docs/technical-report.md).
The original six reconciliation/topological scores retain their meanings.

Generate reference topologies directly from Python with
`generate_references(species, count=20, seed=42)`, or use
`python -m treesignal references`. Supplying `branch_length=1.0` assigns synthetic
lengths for experiments; it does not estimate biological lengths. No auxiliary
executable is needed. An [executable notebook](notebooks/010.branch_lengths.ipynb)
demonstrates comparisons, paralogs, and a directory of tree files.

`TreeSpace` owns the parsed C `topology_space` and can be reused across calls.
The original string-based functions remain available in `treesignal._treesignalc`
for compatibility, but parse their Newick arguments on every call. Install the
DendroPy/NumPy-based `TreeSignal` API with:

```console
python -m pip install '.[legacy]'
```

For development, use an editable installation and run the tests:

```console
python -m pip install --editable '.[test]'
python -m pytest
```

To use conda, the included environment file creates an isolated environment and installs the extension in editable mode:

```console
conda env create --file environment.yml
conda activate genefam-dist
python -m pytest
```

You can then use the package with `import treesignal`. The extension source is in `python/treesignal/_treesignalc.c`; new low-level wrappers can be added
there and the corresponding C implementation can be added under `lib/`.

## Downloading gene families from OMA

[`scripts/download_oma_hogs.py`](scripts/download_oma_hogs.py) downloads the
extant protein, coding-DNA, and 3Di structural-alphabet sequences descended
from genes inferred in an OMA
ancestral genome. It uses only the Python standard library and caches API
responses so an interrupted run can be resumed.

There are two useful ways to define an output family:

- `--grouping ancestral-gene` (the default) writes one FASTA for each HOG at
  the selected ancestral level. If a root family had already duplicated before
  that ancestor, its copies are independent output families.
- `--grouping root-hog` merges all ancestral copies that share a root HOG.
  The accompanying member table retains the level-specific `ancestor_hog_id`,
  so the merged family can be split again without another OMA query.

Start with a small Enterobacterales run:

```console
python scripts/download_oma_hogs.py \
  --level o__Enterobacterales \
  --output-dir data/oma-enterobacterales \
  --grouping ancestral-gene \
  --max-families 10
```

Add `--include-xrefs` to query OMA's per-protein cross-reference endpoint and
include exact UniProtKB accessions and RefSeq identifiers in each member table.
This adds one cached API request per protein. OMA does not expose UniRef50,
UniRef90, or UniRef100 cluster memberships through this endpoint.

To download every family passing the default filters (completeness at least
0.2 and at least four member genes in four species), explicitly use `--all`.
In root-HOG mode, a root family is selected if at least one ancestral-gene
component passes the completeness threshold, then all components of that root
family are retained:

```console
python scripts/download_oma_hogs.py \
  --level o__Enterobacterales \
  --output-dir data/oma-enterobacterales-root-hogs \
  --grouping root-hog \
  --all
```

The result contains:

- `families/*.faa`, `*.fna`, and `*.3di.fasta`: protein, coding-DNA, and 3Di
  FASTA files (use `--sequence-type` to request only one type);
- `members/*.members.tsv`: OMA protein, species, structural source,
  ancestral-HOG, and root-HOG metadata for every sequence, plus UniProt/RefSeq
  cross-references when `--include-xrefs` is used;
- `families.tsv`: a family-level manifest;
- `run.json`: the level, grouping, filters, and API endpoint used;
- `.cache/`: cached OMA JSON responses used to resume or repeat a run. The
  cache is deliberately retained; it can be deleted after a successful run if
  disk space is more important than a fast restart.

Completed family files and `families.tsv` are written atomically and act as
checkpoints. Re-running the same command skips complete families and reuses
the cached JSON unless `--force` or `--refresh-cache` is supplied.

To align each family using the downloaded OMA 3Di strings and project the same
gaps onto its amino-acid sequences:

```console
python scripts/align_oma_hogs.py \
  --input-dir data/oma-enterobacterales
```

The script follows the database construction used by UniCore: it creates
matching Foldseek amino-acid (`<db>`) and 3Di (`<db>_ss`) databases, then runs
`foldmason structuremsa`. It therefore works with OMA IDs such as `WP_...`,
requires no coordinates or network access, and does not run AlphaFold or
ESMFold. Results are written below `structure-alignments/`:

- `alignments/<family>_aa.fa`: FoldMason amino-acid alignment;
- `alignments/<family>_3di.fa`: matching FoldMason 3Di alignment;
- `alignments/<family>.nw`: FoldMason guide tree;
- `structure-alignments.tsv`: restartable family-level manifest;
- `.work/`: failed intermediate databases retained for diagnosis.

Completed alignments are validated and reused by default; `--force` replaces
them. Use `--max-families 1` for a quick integration check, `--threads` to
control FoldMason parallelism, and `--keep-work` to retain every intermediate
database rather than only failed ones.

OMA levels are data-release-specific. The same command works for fungi or any
other ancestral genome after replacing `--level` with the exact level shown by
the [OMA ancestral-genome browser](https://omabrowser.org/oma/genome/). Use a
small `--max-families` run first to validate the name and sampling. The OMA API
defines HOGs at a taxonomic level and exposes their member proteins in its
[REST documentation](https://omabrowser.org/api/docs).

### C library and standalone programs

The standalone programs build with Autotools and discover an installed Curupixá through `pkg-config`. To build them against the current upstream sources, run the following from the repository root with Git, CMake, `pkg-config` and a C compiler installed.

```console
mkdir -p build
git clone --depth 1 https://github.com/leomrtns/curupixa.git build/curupixa-src
cmake -S build/curupixa-src -B build/curupixa \
  -DCMAKE_INSTALL_PREFIX="$PWD/build/curupixa-install" \
  -DCMAKE_INSTALL_LIBDIR=lib -DCURUPIXA_BUILD_TESTS=OFF
cmake --build build/curupixa
cmake --install build/curupixa
export PKG_CONFIG_PATH="$PWD/build/curupixa-install/lib/pkgconfig${PKG_CONFIG_PATH:+:$PKG_CONFIG_PATH}"
mkdir -p build/standalone
cd build/standalone
../../configure --prefix="$HOME/.local"
make
make install
```

This optional standalone installation is independent of the Python package.
See the historical [notebooks directory](notebooks) for examples. The recommended
Python workflow does not require building these executables.


## Programs
Here is a list of standalone programs that will be compiled and installed with autotools. Run them without arguments for a brief explanation
(they are simple but require a rigid structure for the arguments).

- ***gf_distmatrix_genetree_sptree*** given two files, one with a list of gene trees and one with a list of species trees,
  calculates a set of distances between all tree pairs

- ***gf_distsignal_genetree_sptree*** given two files, like the distmatrix program above, but all distances for one gene
  tree per line, as in the tree signature vector

- ***gf_generate_spr_trees*** generates a series of random trees with a given number of SPR operations apart from the next
  one.

- ***gf_spr_distance*** calculates the approximate unrooted SPR distance between consecutive pairs of trees in a nexus file
  (this program assumes single-labelled trees, that is, no paralogs etc. are allowed)

- ***gf_concatenate_trees*** takes two nexus trees (from e.g. [MrBayes](http://nbisweden.github.io/MrBayes) analyses) and merge them by
  excluding first trees and thinning, if needed. It also excludes less frequent trees and assumes unrooted topologies (i.e. it neglects root
  information), important since returns a *trprobs* nexus file. 

- ***gf_find_best_trees*** takes a (large) number of gene families and estimates patristic distance-based species trees, as well as tries to
  find species trees minimising all/some distances. This is an experimental program, intended as a replacement for the `bmc2_maxtree` program from 
  [guenomu](https://bitbucket.org/leomrtns/guenomu/).


## More info
More details to follow, 
- For running the programs, you can have a brief description by running them with no parameters.
- For more details about the calculations and theory, please check the [guenomu software](https://bitbucket.org/leomrtns/guenomu/) and the accompanying publication
  - A Bayesian Supertree Model for Genome-Wide Species Tree Reconstruction, Systematic Biology, 2016 [DOI: 10.1093/sysbio/syu082](http://dx.doi.org/10.1093/sysbio/syu082)
- If you have any question, comment or request please do not hesitate to contact me at leomrtns@gmail.com
- For an (not extensive) introduction on tree distances that I will be focusing on, please have a look at [this talk at UNIL](http://www.slideshare.net/leomrtns/comparing-phylogenetic-trees-20160616).

## Performance of the SPR approximation
The `dSPR` is an approximation to the unrooted SPR which was used on the [recombination detection model](http://www.plosone.org/article/info%3Adoi%2F10.1371%2Fjournal.pone.0002651)
(but faster than the original version and capable of working with arbitrarily large trees). 
The `Hdist` is related to the [clade alignment score](http://bioinformatics.oxfordjournals.org/content/22/1/117), that I rediscovered (with modifications) when speeding up the 
dSPR algortihm.

Notice that our current implementations of these distances can work on mul-trees on a very experimental setting (using the *extended species tree* concept from the 
[mulRF algorithm](https://www.ncbi.nlm.nih.gov/pubmed/25273112)), but the results below assume the same leaf set between trees. 

![](notebooks/performance_hdist.png)
![](notebooks/performance_spr_rf.png)

## License 
Copyright (C) 2016-today  [Leonardo de Oliveira Martins](https://github.com/leomrtns)

genefam-dist is free software; you can redistribute it and/or modify it under the terms of the GNU General Public
License as published by the Free Software Foundation; either version 2 of the License, or (at your option) any later
version (http://www.gnu.org/copyleft/gpl.html).
