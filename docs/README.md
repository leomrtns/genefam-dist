# Genefam-dist documentation

Genefam-dist describes each gene family by a **tree signature**, an ordered vector of scores against a shared panel of reference species trees. Fit or select the panel once, then use the same reference order for every gene family. The `treesignal` Python package can keep that panel in memory and save scores for many families to a table.

| Start here | What you will find |
| --- | --- |
| [Tutorial](tutorial.md) | Compare a pair of trees, score a directory of gene trees, and supply a species mapping for gene copies. |
| [Python API and command line](api.md) | Accepted Newick, metric selection, normalization, copy expansion, and output formats. |
| [Technical report](technical-report.md) | Definitions of the scores, treatment of missing taxa and paralogs, and the boundary between Curupixá and genefam-dist. |
| [Analysis reports](analysis/README.md) | Methods, results and figures, with links to the archived gene trees, reference panels, scores, and scripts for each study. |
| [Historical manuscript](ms001/README.md) | The `ms001` PDF, LaTeX sources, and figures. |

The historical Python notebooks and Evolution 2018 poster are in the [notebooks directory](https://github.com/leomrtns/genefam-dist/tree/main/notebooks). For downloading OMA families or preparing amino-acid and 3Di alignments, see the [repository workflow](https://github.com/leomrtns/genefam-dist#downloading-gene-families-from-oma).

## Install the current package

Building from source requires Python 3.11 or later, Python development headers, and a C17 compiler. Pip supplies CMake in an isolated build. CMake uses an installed Curupixá if its comparison APIs pass a compile-and-link check. Otherwise it fetches the current public Curupixá source from GitHub and links it into the Python extension. The fallback requires Git and network access.

From the repository root, preferably in a virtual environment, run the following command.

```bash
python -m pip install .
```

For an offline build, install a compatible Curupixá and the Python build dependencies in advance, and make the installed CMake package discoverable. Set `CMAKE_PREFIX_PATH` to the installation prefix when it is outside CMake's default search paths.

```bash
CMAKE_PREFIX_PATH=/path/to/curupixa-prefix python -m pip install --no-build-isolation .
```

The native API works with Python numbers and tuples. Install `.[legacy]` for the historical DendroPy/NumPy-based `TreeSignal` class. For local development and tests, use `python -m pip install --editable '.[test]'` and `python -m pytest`. See the [standalone C build instructions](https://github.com/leomrtns/genefam-dist#c-library-and-standalone-programs) for the Autotools interface.

## Choose your inputs and scores

- Use one gene-family tree per file. Use a common ordered set of reference trees with the same species labels in each reference.
- Select `topology` for the six legacy reconciliation and topology scores. Select `patristic`, `wrf`, or `kf` when both gene and reference trees have branch lengths.
- Supply a mapping from each gene-copy label to its species for species-level patristic scores. To compare weighted splits of mapped multicopy families, also enable copy expansion. The tutorial shows both options.
- Record your reference panel, input trees, mappings, metrics and normalization alongside your results. The individual study pages give examples of archived inputs and replay commands. Their historical revision records identify specific runs, while the installation above uses the current software.

## Browse the documentation locally

Docsify renders these Markdown pages in the browser. Start a server from the repository root and open `http://localhost:3000`.

```bash
python -m http.server 3000 --directory docs
```

The theme and scripts load from `cdn.jsdelivr.net`. Markdown and figures are also readable directly in the repository.
