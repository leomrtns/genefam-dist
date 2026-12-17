<!--
Copyright (C) 2026 Leonardo de Oliveira Martins
SPDX-License-Identifier: MIT
-->

# Missing taxa and shared tree references

The synthetic experiment compares two ways of describing a pair of incomplete gene trees. Direct unrooted Robinson–Foulds (RF) compares the two trees on the taxa they share. A reference spectrum compares each tree to the same fuller panel. Every reference contains all 24 species, so each focal tree can use all of its own observed taxa. The resulting vectors share reference coordinates, even when the focal trees differ in species coverage.

## Run the analysis

Run these commands from the repository root with Python 3.12, Git and a C compiler. They install treesignal at the revision used for the recorded run. Set `CC=gcc` if the selected Python defaults to an unavailable compiler.

```sh
cd docs/analysis/missing_taxa
replay=$(mktemp -d)
python3.12 -m venv "$replay/venv"
. "$replay/venv/bin/activate"
historical_commit=fb07e72c397f313ef1ddbf93375fe211b539da94
python -m pip install -r requirements.txt \
  "treesignal @ git+https://github.com/leomrtns/genefam-dist.git@$historical_commit"
python missing_taxa.py --output "$replay/missing_taxa" --treesignal-commit "$historical_commit"
python branch_length_control.py --output "$replay/branch_length_control"
```

The recorded run used treesignal from `fb07e72c397f313ef1ddbf93375fe211b539da94`. The command-line options let you change the random seed, number of independent batches, genes per generating history, mask repetitions and species-tree branch scale. A smoke run can use `--batches 1 --genes-per-history 4 --mask-replicates 1`.

## Design

- In each batch, three fixed 24-species histories differ in topology. Simulated genes follow the multispecies coalescent with one copy per species. The default has three independent batches and 18 genes per history in each batch. Nonzero internal branch lengths and population parameters allow incomplete lineage sorting.
- Each panel has 18 distinct complete reference topologies. The mixed panel includes three generating topologies, three one-NNI neighbours, and 12 distant references. The second panel contains only distant references. Each distant tree comes from its own seeded native reference draw and has normalized RF of at least 0.5 to every generating topology. The mixed panel is an oracle control with access to the generating histories.
- At 18, 12, 8 and 6 of 24 retained species, each mask repetition samples a fixed-size subset uniformly without replacement. Independent masks sample separately for each gene. Common masks use one subset for all genes and isolate loss of taxa without differential overlap. Masking never uses generating labels or sequence data.
- Direct RF is the symmetric difference of induced unrooted split sets divided by `2 × (shared species − 3)`. It uses four shared species at minimum, with six and eight species as sensitivity cutoffs. Spectra use the six native normalized topology scores. The RF-only spectrum isolates reference coordinates from the effect of adding metrics. Distances between spectra are the root mean square of coordinate differences. Nonfinite and negative native missing-data sentinels are excluded.
- The pair-restricted RF spectrum is a bridge control. It uses the mixed panel, but projects both genes and each reference to the same two-gene taxon intersection before computing each RF score. Its distance uses the same RMS function as the full-panel RF spectrum. It only exists for pairs above the shared-species cutoff. This tests whether any discrimination advantage is associated with retaining each focal tree’s observed taxa or with landmark coordinates alone.
- Coverage is the fraction of all possible pairs with a distance. For comparisons of discrimination and rank recovery, all methods use the same pair subset passing the direct-RF cutoff and all spectrum checks. A secondary ROC AUC uses each method’s own available pairs and depends on which pairs are available.
- ROC AUC is the probability that a same-history pair is closer than a different-history pair, with half credit for ties. Spearman correlation against complete-data direct RF measures preservation of complete tree-pair distances up to rank. Correlation against each method’s own complete-data distance measures stability to masking. Statistics such as AUC with only one class are recorded as `nan`. Percentiles summarize runs across batches and masks at the level of the data set.

The study uses independent simulated single-copy loci of known ancestry and controlled deletion. The rank comparison uses complete-data direct RF as its target. Interpret numerical coverage alongside same-history AUC and rank recovery to separate availability from biological signal in this simulation.

## Outputs

- `settings.json` records parameters. Each `batch_*` directory preserves full simulated gene trees, generating histories, species trees, ordered reference panels and exact taxon masks.
- `replicates.tsv` records coverage, same/different-history pair counts and metrics for each simulated batch and mask realization. `summary.tsv` aggregates descriptive 10th percentiles, medians, 90th percentiles and the number of finite results. `missing_taxa.pdf` and `.png` show representative comparisons at the four-species cutoff.
- The separate branch-length control constructs two reference length profiles on one topology. Twenty noisy gene trees per profile have independent overall scaling and per-edge noise. It reports how often each normalized length-aware distance is strictly closer to the matching profile, while all original topology scores remain zero. It tests relative-length sensitivity under controlled inputs.

## Recorded result

Each independent-mask cell below summarizes 36 masked data sets. The cutoff is at least four shared species. AUC columns use the same valid pairs across methods. All fuller-panel RF spectra had 100% coverage of pairs at each retention level in this simulated setting.

| Species per gene | Mean pair overlap | Direct RF coverage | Direct RF AUC | Mixed fuller RF AUC | Mixed RF on pair intersection AUC | Decoy fuller RF AUC |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 18 | 13.50 | 100% | 0.997 | 1.000 | 0.999 | 0.640 |
| 12 | 5.99 | 98.1% | 0.868 | 0.998 | 0.869 | 0.556 |
| 8 | 2.67 | 22.2% | 0.734 | 0.978 | 0.730 | 0.561 |
| 6 | 1.49 | 1.7% | 0.726 | 0.894 | 0.729 | 0.628 |

With 8 taxa retained independently, the mixed fuller panel yielded 0.980 AUC across all pairs, whereas the distant fuller panel yielded 0.527. The pair-intersection mixed variant and direct RF had similar AUC on the jointly valid pairs. Under a common 8-taxon mask all pairs were valid, with AUC 0.975 for direct RF and 0.994 for the fuller mixed RF spectra. With 18 taxa retained independently, direct RF better preserved the complete-data RF ranks than the mixed fuller spectra, with correlations of 0.829 and 0.740. With 8 taxa retained independently, these correlations were 0.381 and 0.672, respectively, on the eligible subset.

At 6 taxa retained independently, the four-species cutoff left a median of just 24 eligible pairs out of 1,431. At 8 retained taxa the six-species cutoff left a median of 6 pairs. These small complete-case subsets cannot stand in for the whole dataset.

The branch-length control recovered the matching profile for all 40 trees with normalized patristic, weighted RF and Kuhner–Felsenstein distances. All six topology scores were zero against both reference profiles.
