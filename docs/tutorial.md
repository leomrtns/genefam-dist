<!--
Copyright (C) 2026 Leonardo de Oliveira Martins
SPDX-License-Identifier: MIT
-->

# A single Python workflow

Start with inferred gene and reference trees in Newick format. The three
length-aware metrics require complete, finite, nonnegative branch lengths on
both inputs. Use raw scores for branches with comparable units and scale.
Choose `normalize=True` to compare relative path or edge lengths. Select
`metrics="topology"` to calculate the six historical scores from topology alone.

Use binary Newick trees (an unrooted root may have three children), with unique
unquoted leaf labels. Remove square-bracket comments and quoted labels from
tree-inference output before loading it. Internal support labels are accepted
but ignored. If lengths occur, every non-stem edge must have one. See the
[supported input format](api.md) for details.

## Compare small trees

```python
from treesignal import TreeAnalysis, TreeSpace

gene = TreeSpace("((A:1,B:1):1,(C:1,D:1):1);")
references = TreeSpace(
    "((A:1,B:1):1,(C:1,D:1):1);"
    "((A:2,B:1):1,(C:1,D:1):1);",
    rooted=True,
)
analysis = TreeAnalysis(references)
scores = analysis.compare(gene)
print(scores)

assert scores["patristic"][0] == 0.0
assert scores["wrf"] == (0.0, 1.0)
assert scores["kf"] == (0.0, 1.0)
```

The two references share a topology but differ in the pendant length for `A`.
They remain separate reference alternatives. The second patristic score is
`sqrt(3/6)`: three of the six species pairs differ by one unit. The wRF and KF
scores are both one because exactly one split length differs by one unit.

Reuse `analysis` for each new gene family. It retains the parsed reference
panel and passes native tree objects to the extension. Curupixá calculates
the path sums and weighted split distances.

## Capture diagnostics for one analysis

```python
from treesignal import Context, TreeAnalysis

events = []
context = Context(level="info", logger=lambda level, message: events.append((level, message)))
analysis = TreeAnalysis("((A:1,B:1):1,(C:1,D:1):1);", context=context)
scores = analysis.compare("((A:2,B:1):1,(C:1,D:1):1);")
```

The callable receives the emitted level and message as strings. You can also
give `Context` a `log_file` path or pass the same context to `analyze_files`
and `generate_references`. See the [context API](api.md#context).

## Paralogs and absent species

Use unique gene-copy labels and an explicit dictionary identifying their species:

```python
from math import isclose, sqrt

gene = TreeSpace("(((A_1:0.5,A_2:0.5):0.5,B_1:1):1,(C_1:1,D_1:1):1);")
mapping = {"A_1": "A", "A_2": "A", "B_1": "B", "C_1": "C", "D_1": "D"}
scores = analysis.compare(
    gene,
    metrics=("patristic", "wrf", "kf"),
    gene_to_species=mapping,
    aggregation="min",
    copy_expansion=True,
)

assert scores["patristic"][0] == 0.0
assert isclose(scores["wrf"][0], 1.5)
assert isclose(scores["kf"][0], sqrt(0.75))
```

`min` uses the shortest path between copies for each species pair, and `mean`
uses the average. For the first reference, the distances from either copy of
`A` to the other species match the reference distances from `A`. Weighted RF
and KF also account for the allocation of length among edges. Copy expansion
places `A_1` and `A_2` on zero-length edges attached below the original `A`
edge. Three split lengths differ by 0.5, giving wRF of 1.5 and KF of
`sqrt(0.75)`.

Map every gene tip, including those whose species is absent from the reference.
Length comparisons omit the unshared species and require at least two shared
species. Report the size of the intersection when comparing results across
families. For a species-level patristic signature alone, set
`metrics="patristic"` and omit `copy_expansion`. [Metric definitions and
coverage limits](technical-report.md)

## One gene-family tree per file

Assume you have already inferred branch-length trees from your homologous gene
sets. Put exactly one tree in each family file and your ordered reference panel
in `references.nwk`. In Python:

```python
from pathlib import Path
from treesignal import analyze_files

rows = analyze_files(
    sorted(Path("families").glob("*.nwk")),
    references=Path("references.nwk").read_text(),
    output="signatures.tsv",
    metrics=("patristic", "wrf", "kf"),
    normalize=True,
)
```

The equivalent command line uses the same analysis code:

```bash
python -m treesignal analyze \
  --references references.nwk \
  --genes 'families/*.nwk' \
  --output signatures.tsv \
  --metrics patristic wrf kf \
  --normalize
```

Output is a tidy table with columns `family`, `reference`, `metric`, and `value`.
Retain the reference file with the results so reference indices can be traced to
the original input order. Invalid input is reported with the family filename.

For gene-copy labels, create a two-column TSV mapping without a header. The
first column is the gene label and the second is its species label.

```text
A_1	A
A_2	A
B_1	B
C_1	C
D_1	D
```

```bash
python -m treesignal analyze \
  --references references.nwk --genes 'families/*.nwk' \
  --mapping mapping.tsv --metrics patristic --aggregation min \
  --normalize --output signatures.tsv
```

To include weighted split distances with this mapping, add `--copy-expansion`
and use `--metrics patristic wrf kf`.

The existing OMA download and alignment scripts are data preparation steps.
Their FoldMason guide trees are not automatically validated evolutionary trees:
infer and assess gene-family trees with a suitable model before this analysis.
Large OMA data acquisition is not required to execute the example.

## Generate a reference panel from Python

For topology exploration, reference generation is part of the same package:

```python
from treesignal import generate_references, TreeAnalysis

references = generate_references(
    ["A", "B", "C", "D"], count=20, n_spr=1, seed=42, branch_length=1.0
)
analysis = TreeAnalysis(references)
```

Or save the generated panel for reuse:

```bash
python -m treesignal references --species species.txt \
  --count 20 --spr 1 --seed 42 --branch-length 1 \
  --output references.nwk
```

`species.txt` contains one species label per line. SPR neighbours can revisit
the same topology; `count` is a requested panel size, not a promise of unique
trees. A positive seed makes generation reproducible; seed zero requests the
native random initialization. Generated trees have unit unrooted edge lengths
by default. `branch_length=1.0` explicitly requests that default; another value
scales those synthetic edges. Generation does not estimate rates, times, or a biological
species tree. For biological length comparisons, prefer inferred reference
lengths from an appropriate data set and model.

The Python calls and commands above generate references and score collections
through the same native extension.

## Executable example

[`notebooks/010.branch_lengths.ipynb`](https://github.com/leomrtns/genefam-dist/blob/main/notebooks/010.branch_lengths.ipynb)
contains a small self-contained version of the examples, including temporary
family files and a result table. It uses only the installed `treesignal` package
and the Python standard library; the notebook frontend itself requires Jupyter.
