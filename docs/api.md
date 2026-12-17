<!--
Copyright (C) 2026 Leonardo de Oliveira Martins
SPDX-License-Identifier: MIT
-->

# API and command line

## Recommended interface

```python
from treesignal import Context, TreeSpace, TreeAnalysis, analyze_files, generate_references
```

The Python package includes a native extension that uses Curupixá for path
distances, weighted splits, RF, Hdist assignment, and reconciliation counts.
The interface accepts Python objects and Newick strings.
[Installation](https://github.com/leomrtns/genefam-dist#installation)

### Context

`Context(level="warning", log_file=None, logger=None)` configures diagnostics
for one workflow. Its threshold accepts `fatal`, `error`, `warning`, `info`,
`verbose`, or `debug`. Pass a file path to write diagnostics to a file, a
callable `logger(level, message)` to receive them in Python, or both. Callback
arguments are strings. If a logger raises, Python reports the callback error
through `sys.unraisablehook` and preserves the calculation's result or
original exception. When neither destination is set, diagnostics use the
native standard-error output.

The context is optional. Without one, insufficient coverage emits a warning to
standard error, and input and calculation errors raise Python exceptions.
Each operation can accept its own `context=`. When you omit it, comparisons
use the reference's context first and then the gene tree's context. A context
does not change distance values or the meaning of a seed.

The extension gives each CPython interpreter its own native module state.
Create contexts and trees in the interpreter that will use them.

### `TreeSpace(newick, rooted=False, *, context=None)`

Parse a string containing one or more Newick trees and own their native C
structures until the Python object is destroyed. All trees in one space must
use the same unique leaf labels. Gene copies should use distinct labels and an
explicit gene-to-species mapping for the analysis interface.

`ntrees` counts input trees; `ndistinct` describes stored native alternatives.
Branch-length inputs retain their alternatives in input order, including trees
with identical topology and different lengths. Historical topology-only spaces
may compact repeated topologies. `rooted` controls the topology-only comparison
of alternatives; the branch-length split metrics are unrooted.

`taxa` exposes the native leaf-label order. `newick` serializes the stored panel,
and `has_branch_lengths` is true when every stored tree has complete lengths.
For a tree with lengths, `patristic_matrix(index=0, *, context=None)` returns a tuple of rows in
`taxa` order. The index is zero-based in the stored panel. The entries are raw
path sums with a zero diagonal and exclude the root stem. The `context`
attribute exposes the context retained by the space.

Lengths must be finite and nonnegative. If any edge is annotated with a length,
supply lengths for all non-stem edges; incomplete lengths raise `ValueError`.
The Python reader accepts trees with at least three leaves, binary internal branching,
and an optional trifurcating root for an unrooted tree. Taxon labels must be
unique, simple, unquoted labels without whitespace. Internal support labels are
accepted and ignored. Quotes, square-bracket comments, and Nexus input are not
supported; remove such annotations before passing output from tree-inference
programs to `TreeSpace`. Excessive nesting (over 512 levels) is rejected.
These limits apply at the `TreeSpace` input boundary, before Curupixá computes
the distances. Any copy expansion happens internally after parsing.

### `TreeAnalysis(references, *, context=None)`

Accept a `TreeSpace` or Newick string and retain the reference panel for reuse.

```python
analysis.compare(
    gene,
    metrics=("patristic", "wrf", "kf"),
    normalize=False,
    gene_to_species=None,
    aggregation="min",
    copy_expansion=False,
    context=None,
)
```

`gene` is a native space or Newick string containing one gene-family tree.
Returns a dictionary keyed by metric name; each value is an ordered tuple of
reference scores. `gene_to_species` maps unique gene-copy labels to reference
species labels. With no mapping the label itself identifies the species.

The context passed to `compare` takes precedence over the analysis context,
followed by the contexts retained by the references and the gene tree. The
selected context applies to native parsing and distance calculations in that
comparison.

| Metric | Definition | Applicable data |
| --- | --- | --- |
| `patristic` | RMS discrepancy between species-pair path matrices | Single-copy or mapped paralogous families |
| `wrf` | L1 difference between unrooted split lengths | Single-copy species labels or explicit copy expansion |
| `kf` | L2 (Kuhner–Felsenstein) split-length difference | Single-copy species labels or explicit copy expansion |
| `topology` | Original six topological scores | Existing legacy gene-label mapping semantics |

The `topology` result is flattened in reference-major order, with six entries
per reference: duplications, losses, deep coalescences, RF, Hdist, approximate
SPR. `normalize=False` returns raw counts; `normalize=True` uses the existing
theoretical upper bounds. These scores use only topology. Every gene label
must contain a reference species label, using the historical case-insensitive
matching rule. To use a nonidentity `gene_to_species` mapping for length scores,
request topology in a separate call with labels that satisfy that rule.

The approximate SPR score can change across releases when several split
assignments have equal cost. Current builds use Curupixá for these assignments.
Use the recorded software revision to reproduce the original scores in an
archived analysis.
A single-copy family needs at least five represented species for these six
scores. When there are too few represented species or usable splits, the
topology vector contains `-1` for every entry.

Length comparisons require complete branch lengths and at least two shared
species. Supply a species label for every gene tip when using `gene_to_species`.
Tips mapped to a species absent from the reference are omitted. For
`patristic`, `aggregation="min"` uses the minimum cross-copy path distance and
`aggregation="mean"` averages all cross-copy distances for the species pair.

Pass both `gene_to_species` and `copy_expansion=True` to use mapped `wrf` and
`kf`. After pruning to shared species, Curupixá attaches the copies of each
multiply represented species by zero-length edges beneath its reference tip.
The original species edge is preserved. This defines a reference baseline
with zero within-species path lengths. The high-level `patristic` result still
uses species pairs and the requested `aggregation`.

### Normalization

`normalize=False` retains input branch-length units. With `normalize=True`:

- `patristic`: divide each paired species matrix by its own mean upper-triangle
  entry after projecting to the shared species. Compute the RMS of these scaled
  entries. An all-zero matrix remains zero.
- `wrf` and `kf`: divide each induced tree's edge lengths by its own total
  length before comparing its split vector. An all-zero tree remains zero.

These operations remove overall scale independently in the two inputs. They
are **not** `phangorn`'s sum-of-lengths normalization of the raw wRF score.
Both raw and normalized scores can be useful; record which was used. Neither
normalization corrects for inference bias, taxon sampling, or nonuniform rates.

### `analyze_files(paths, references, output=None, ..., context=None)`

Read exactly one Newick tree from each path, reuse one reference object, and
return rows with fields `family`, `reference`, `metric`, and `value`. Supply
`output` to write a TSV. Reference indices are 1-based. The `topology` metric is
expanded into named rows `duplication`, `loss`, `deep_coalescence`, `rf`, `hdist`,
and `spr`. Metric selection, normalization, mapping, aggregation, and
`copy_expansion` follow `TreeAnalysis.compare`. Use `context=` for all families
in the batch, including when `references` is an existing `TreeAnalysis`.
Errors identify the relevant input file.
Use deterministic path order and retain reference/input files alongside output.

### `generate_references(species, count=20, n_spr=1, seed=0, branch_length=None, *, context=None)`

Create a native reference panel with the supplied species labels and SPR
generation parameters, without spawning a standalone executable. Each call
uses its own Curupixá random stream. A positive seed reproduces a panel within
this implementation, and zero chooses native random initialization. Use the
recorded software revision to regenerate panels from analyses that used the
historical random generator. Supply at least
four unique, simple species labels. The initial tree counts toward `count`, and
the chain can revisit a topology. Generated trees
have unit unrooted edge lengths by default; the two edges incident to the
artificial degree-two root are each half a unit. Supplying `branch_length`
scales all these synthetic edge lengths. Lengths are not estimated from data
by reference generation. The returned `TreeSpace` retains the supplied context.

## Native numerical interface

For callers working directly with native objects:

```python
from treesignal import from_tree_spaces_lengths

values = from_tree_spaces_lengths(gene, references, normalize=False, copy_mapping=None, context=None)
```

Supply a `TreeSpace` for the gene tree and another for the reference panel. The
flat result contains the triple `(patristic_rms, weighted_rf, kuhner_felsenstein)`
for each reference in stored order. The default comparison uses exact tip
labels and induced common-species trees. The keyword-only `copy_mapping` takes
one zero-based `references.taxa` index per element of `gene.taxa`. Use `-1` for a
tip whose species is absent from the reference. With this mapping, all three
scores use gene copies as coordinates. The patristic RMS includes pairs of
copies from the same species, whose reference path length is zero. Use
`TreeAnalysis.compare` for a species-level min or mean patristic comparison.

With `normalize=True`, each path matrix is scaled by its own mean on the
selected coordinates and each split vector by its own induced tree length.

`from_tree_spaces`, `from_tree_spaces_rescale`, and
`from_tree_spaces_pvalue` preserve the established topology-only interfaces.
Their input is native `TreeSpace` objects. The native `generate_tree_space`,
the `from_tree_spaces*` functions and the legacy native `fromtrees*` functions
accept keyword-only `context=`. `TreeSignal` and the low-level legacy native
wrappers also accept it after installing `treesignal[legacy]`.

## C library

Include `genefam_context.h` for the status-returning C comparisons.
`genefam_compare_topology_spaces_with_context`,
`genefam_compare_topology_spaces_pvalue_with_context`, and
`genefam_compare_length_spaces_with_context` accept parsed tree spaces and an
optional Curupixá runtime. Create a runtime with `crpx_global_init`, configure
its log level or destination with Curupixá, and call `crpx_global_finalise`
after all calls using it have finished. The comparisons log through that runtime
when supplied. Pass `NULL` for a silent comparison.

Check the returned `crpx_status` and release successful score arrays with
`free`. For topology scores, `CRPX_OK` with `comparable == 0` indicates
insufficient taxon coverage, and the scores are `-1`. Concurrent comparisons
can read the same parsed tree spaces. Keep the spaces alive and leave them
unchanged until the comparisons finish. Some allocations in the legacy
topology and approximate SPR workspaces can still exit on out-of-memory errors.

The standalone programs use Curupixá's random generator. Replaying runs from
before this change requires the original software revision to recover the same
random sequence. The low-level C adapters expose opaque random streams and
discrete samplers, and the taxon and split maps now use Curupixá storage. Some
legacy low-level hash and generator helpers have been removed. The shared C
library uses ABI version 1. Rebuild native clients against the updated headers
and use the published functions to work with these objects.

## Command line

The two operations in `python -m treesignal` cover reference generation and
analysis. Run `python -m treesignal --help`, `analyze --help`, or
`references --help` for the accepted options. Use `--mapping mapping.tsv
--copy-expansion --metrics wrf kf` for weighted RF and KF on mapped multicopy
families. The [tutorial](tutorial.md) gives
complete file-based examples. The older C programs and OMA preparation scripts
are retained for existing users; they are independent of the recommended
analysis interface.
