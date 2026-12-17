# Copyright (C) 2026 Leonardo de Oliveira Martins
# SPDX-License-Identifier: MIT

"""One workflow for comparing gene-family files with reusable reference trees.

The native objects own their tree pointers; Newick is only used at input/output
boundaries. This module needs neither NumPy nor DendroPy.
"""

import csv
import glob
from itertools import combinations
import math
import os
from pathlib import Path
import re
import tempfile

from . import _treesignalc


LENGTH_METRICS = ("patristic", "wrf", "kf")
TOPOLOGY_METRICS = ("duplication", "loss", "deep_coalescence", "rf", "hdist", "spr")


def _context_options(context):
    if context is None:
        return {}
    if not isinstance(context, _treesignalc.Context):
        raise TypeError("context must be a Context or None")
    return {"context": context}


def _tree_space(trees, rooted=False, *, context=None):
    options = _context_options(context)
    if isinstance(trees, str):
        return _treesignalc.TreeSpace(trees, rooted=rooted, **options)
    if not isinstance(trees, _treesignalc.TreeSpace):
        raise TypeError("trees must be Newick text or a TreeSpace")
    if not trees.ntrees:
        raise ValueError("TreeSpace is uninitialized")
    return trees


def _metrics(metrics):
    if isinstance(metrics, str):
        metrics = (metrics,)
    metrics = tuple(metrics)
    if not metrics:
        raise ValueError("select at least one metric")
    if len(set(metrics)) != len(metrics):
        raise ValueError("metrics must not contain duplicates")
    unknown = set(metrics).difference((*LENGTH_METRICS, "topology"))
    if unknown:
        raise ValueError("unknown metrics: " + ", ".join(sorted(unknown)))
    return metrics


def _rms_difference(first, second, normalize):
    if normalize:
        first_mean = math.fsum(value / len(first) for value in first)
        second_mean = math.fsum(value / len(second) for value in second)
        first = [value / first_mean for value in first] if first_mean else first
        second = [value / second_mean for value in second] if second_mean else second
    scale = math.sqrt(len(first))
    return math.hypot(*((x - y) / scale for x, y in zip(first, second)))


class TreeAnalysis:
    """Retain reference trees once and compare individual gene-family trees.

    ``compare`` returns one tuple per selected metric, in reference-tree order.
    Patristic distances use the species shared by the family and references.
    With paralogs, supply an explicit ``gene_to_species`` mapping and choose
    minimum (default) or mean cross-copy distances. Weighted RF and KF compare
    identically labelled taxa by default. With ``copy_expansion=True``, they
    compare the family to references expanded into the same labelled gene copies.
    """

    def __init__(self, references, *, context=None):
        self.references = _tree_space(references, rooted=True, context=context)
        self.context = context

    def compare(self, gene, metrics=LENGTH_METRICS, normalize=False,
                gene_to_species=None, aggregation="min", *, copy_expansion=False, context=None):
        metrics = _metrics(metrics)
        if aggregation not in {"min", "mean"}:
            raise ValueError("aggregation must be 'min' or 'mean'")
        if context is None:
            context = self.context
        if context is None:
            context = self.references.context
        if context is None and isinstance(gene, _treesignalc.TreeSpace):
            context = gene.context
        options = _context_options(context)
        gene = _tree_space(gene, context=context)
        if gene.ntrees != 1:
            raise ValueError("each gene family must contain exactly one tree")
        if gene_to_species is not None:
            missing = set(gene.taxa).difference(gene_to_species)
            if missing:
                raise ValueError("missing gene-to-species mapping for: " + ", ".join(sorted(missing)))
            if any(not isinstance(gene_to_species[label], str) or not gene_to_species[label]
                   for label in gene.taxa):
                raise ValueError("mapped species labels must be nonempty strings")
            unsupported_mapping = "topology" in metrics or (
                not copy_expansion and any(metric in metrics for metric in ("wrf", "kf"))
            )
            if unsupported_mapping and any(gene_to_species[label] != label for label in gene.taxa):
                if copy_expansion:
                    raise ValueError("topology uses legacy gene-label matching, independently of gene-to-species mapping")
                raise ValueError("gene-to-species mapping is supported for patristic distances; "
                                 "use metrics=('patristic',) for paralogous or renamed leaves")
        result = {}
        if "patristic" in metrics:
            result["patristic"] = self._patristic(gene, normalize, gene_to_species, aggregation, **options)
        if "wrf" in metrics or "kf" in metrics:
            copy_mapping = None
            if copy_expansion and gene_to_species is not None:
                reference_ids = {label: index for index, label in enumerate(self.references.taxa)}
                copy_mapping = tuple(reference_ids.get(gene_to_species[label], -1) for label in gene.taxa)
            values = _treesignalc.from_tree_spaces_lengths(
                gene, self.references, normalize=bool(normalize), copy_mapping=copy_mapping, **options,
            )
            for metric, offset in (("wrf", 1), ("kf", 2)):
                if metric in metrics:
                    result[metric] = tuple(values[offset::3])
        if "topology" in metrics:
            function = (_treesignalc.from_tree_spaces_rescale if normalize
                        else _treesignalc.from_tree_spaces)
            result["topology"] = function(gene, self.references, **options)
        return {metric: result[metric] for metric in metrics}

    def _patristic(self, gene, normalize, gene_to_species, aggregation, *, context=None):
        if not gene.has_branch_lengths or not self.references.has_branch_lengths:
            raise ValueError("patristic distances require complete nonnegative branch lengths "
                             "on the gene and reference trees")
        gene_tips_by_species = {}
        for index, label in enumerate(gene.taxa):
            species = label if gene_to_species is None else gene_to_species[label]
            gene_tips_by_species.setdefault(species, []).append(index)
        reference_ids = {label: index for index, label in enumerate(self.references.taxa)}
        shared_species = sorted(gene_tips_by_species.keys() & reference_ids.keys())
        if len(shared_species) < 2:
            raise ValueError("patristic distances require at least two shared species")
        species_pairs = list(combinations(shared_species, 2))
        options = _context_options(context)
        gene_matrix = gene.patristic_matrix(**options)
        gene_paths = []
        for first_species, second_species in species_pairs:
            copy_paths = [gene_matrix[i][j] for i in gene_tips_by_species[first_species]
                          for j in gene_tips_by_species[second_species]]
            if aggregation == "min":
                gene_paths.append(min(copy_paths))
            else:
                gene_paths.append(math.fsum(length / len(copy_paths) for length in copy_paths))

        distances = []
        for index in range(self.references.ndistinct):
            matrix = self.references.patristic_matrix(index, **options)
            reference_paths = [matrix[reference_ids[a]][reference_ids[b]] for a, b in species_pairs]
            if not all(math.isfinite(length) for length in (*gene_paths, *reference_paths)):
                raise ValueError("patristic path distances exceed the finite numeric range")
            distances.append(_rms_difference(gene_paths, reference_paths, normalize))
        return tuple(distances)


def generate_references(species, count=20, n_spr=1, seed=0, branch_length=None, *, context=None):
    """Generate an SPR chain in the native library, with the supplied labels.

    ``count`` includes the initial random tree. A nonzero seed is reproducible.
    Edges have unit lengths (the artificial root splits one unit edge in half).
    ``branch_length`` rescales these synthetic edges; these are reference design
    choices, not estimates of species divergence times.
    """
    if isinstance(species, (str, bytes)):
        raise TypeError("species must be a sequence of labels, not a string")
    species = tuple(species)
    if len(species) < 4:
        raise ValueError("reference generation requires at least four species")
    if len(set(species)) != len(species):
        raise ValueError("species labels must be unique")
    if any(not isinstance(label, str) or re.fullmatch(r"[A-Za-z0-9_.|+\-/]+", label) is None
           for label in species):
        raise ValueError("species labels must be simple unquoted Newick labels")
    for value, name in ((count, "count"), (n_spr, "n_spr"), (seed, "seed")):
        if isinstance(value, bool) or not isinstance(value, int):
            raise TypeError(name + " must be an integer")
    if count < 1 or n_spr < 1 or not 0 <= seed <= 2**64 - 1:
        raise ValueError("count and n_spr must be positive; seed must be an unsigned 64-bit integer")
    if branch_length is not None:
        branch_length = float(branch_length)
        if not math.isfinite(branch_length) or branch_length < 0:
            raise ValueError("branch_length must be finite and nonnegative")
    options = _context_options(context)
    generated = _treesignalc.generate_tree_space(len(species), count, n_spr, seed, **options)
    mapping = {"T" + str(index + 1): label for index, label in enumerate(species)}
    newick = re.sub(r"(?<=[(,])T[0-9]+(?=[:),;])", lambda match: mapping[match.group()], generated.newick)
    if branch_length is not None:
        newick = re.sub(r":([^,);\s]+)", lambda match: ":" + format(float(match.group(1)) * branch_length, ".17g"), newick)
    return _treesignalc.TreeSpace(newick, rooted=True, **options)


def _paths(paths):
    if isinstance(paths, (str, os.PathLike)):
        paths = [paths]
    expanded = []
    for pattern in paths:
        pattern = os.fspath(pattern)
        matches = sorted(glob.glob(pattern))
        if not matches:
            raise ValueError("no gene-tree files match: " + pattern)
        expanded.extend(Path(path) for path in matches)
    expanded = sorted(set(expanded), key=str)
    if not expanded:
        raise ValueError("at least one gene-tree file is required")
    names = [path.name for path in expanded]
    if len(set(names)) != len(names):
        raise ValueError("gene-tree filenames must be unique across input directories")
    return expanded


def _write_rows(output, rows):
    output = Path(output)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", newline="",
                                         dir=output.parent, prefix="." + output.name + ".", delete=False) as handle:
            temporary = Path(handle.name)
            writer = csv.DictWriter(handle, fieldnames=("family", "reference", "metric", "value"), delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)
        os.replace(temporary, output)
    finally:
        if temporary is not None and temporary.exists():
            temporary.unlink()


def analyze_files(paths, references, output=None, metrics=LENGTH_METRICS,
                  normalize=False, gene_to_species=None, aggregation="min", *,
                  copy_expansion=False, context=None):
    """Compare one Newick tree per file and optionally save a tidy TSV table.

    Each row has ``family`` (filename), 1-based ``reference``, ``metric``, and
    ``value`` fields. Inputs are sorted for repeatable output. The output is
    replaced only after all input trees have been successfully analyzed.
    ``copy_expansion`` and ``context`` follow ``TreeAnalysis.compare``.
    """
    paths = _paths(paths)
    if output is not None and Path(output).resolve() in {path.resolve() for path in paths}:
        raise ValueError("output must not overwrite an input gene-tree file")
    if isinstance(references, TreeAnalysis):
        analysis = references
        options = _context_options(context)
    else:
        analysis = TreeAnalysis(references, context=context)
        options = {}
    rows = []
    for path in paths:
        try:
            distances = analysis.compare(path.read_text(encoding="utf-8"), metrics=metrics,
                                         normalize=normalize, gene_to_species=gene_to_species,
                                         aggregation=aggregation, copy_expansion=copy_expansion,
                                         **options)
        except (OSError, ValueError, TypeError, _treesignalc.error) as error:
            raise ValueError(str(path) + ": " + str(error)) from error
        for metric, values in distances.items():
            for index, value in enumerate(values):
                if metric == "topology":
                    name = TOPOLOGY_METRICS[index % len(TOPOLOGY_METRICS)]
                    reference = index // len(TOPOLOGY_METRICS) + 1
                else:
                    name = metric
                    reference = index + 1
                rows.append({"family": path.name, "reference": reference,
                             "metric": name, "value": value})
    if output is not None:
        _write_rows(output, rows)
    return rows
