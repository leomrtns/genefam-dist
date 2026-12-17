#!/usr/bin/env python3
# Copyright (C) 2026 Leonardo de Oliveira Martins
# SPDX-License-Identifier: MIT

"""Score held-out OMA gene trees against bootstrapped training references."""

import argparse
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
from hashlib import sha256
from importlib.metadata import version
from itertools import combinations
import json
import math
from pathlib import Path
import random
import re
from statistics import median

import dendropy
from treesignal import TreeAnalysis, TreeSpace


HERE = Path(__file__).resolve().parent
SEED = 61251
N_REFERENCES = 3
MAX_DRAWS = 500
SCORE_FIELDS = ("family", "species", "copies", "sites", "panel", "reference",
                "metric", "value")


@dataclass
class Family:
    name: str
    partition: str
    sites: int
    tree: TreeSpace
    mapping: dict[str, str]
    digest: str

    @property
    def single_copy(self):
        return len(set(self.mapping.values())) == len(self.mapping)


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(rows)


def read_species(path):
    labels = [row["species"] for row in read_tsv(path)]
    if len(labels) < 4 or len(labels) != len(set(labels)):
        raise ValueError("species.tsv needs at least four distinct OMA species codes")
    if any(re.fullmatch(r"[A-Z0-9]{5}", label) is None for label in labels):
        raise ValueError("species.tsv needs five-character OMA species codes")
    return sorted(labels)


def read_families(path, directory, species):
    families = []
    seen = set()
    for row in sorted(read_tsv(path), key=lambda row: row["family"]):
        name = row["family"]
        if not name or Path(name).name != name or name in seen:
            raise ValueError(f"invalid or duplicate family name {name!r}")
        seen.add(name)
        partition = row["partition"]
        if partition not in {"train", "test"}:
            raise ValueError(f"{name}: unsupported partition {partition!r}")
        filename = directory / f"{name}.nwk"
        payload = filename.read_bytes()
        try:
            tree = TreeSpace(payload.decode("utf-8"))
        except ValueError as error:
            raise ValueError(f"{filename}: {error}") from error
        if tree.ntrees != 1 or not tree.has_branch_lengths:
            raise ValueError(f"{filename}: expected one tree with complete branch lengths")
        mapping = {label: label[:5] for label in tree.taxa}
        observed = set(mapping.values())
        if not observed.issubset(species) or any(
                re.fullmatch(r"[A-Z0-9]{5}\d+", label) is None for label in mapping):
            raise ValueError(f"{filename}: unexpected OMA gene identifiers")
        if len(observed) < 4 or len(observed) != int(row["species"]):
            raise ValueError(f"{filename}: observed species count disagrees with the manifest")
        if len(tree.taxa) != int(row["copies"]):
            raise ValueError(f"{filename}: observed copy count disagrees with the manifest")
        sites = int(row["sites"])
        if sites < 1:
            raise ValueError(f"{name}: alignment sites must be positive")
        families.append(Family(name, partition, sites, tree, mapping, sha256(payload).hexdigest()))
    if {family.partition for family in families} != {"train", "test"}:
        raise ValueError("families.tsv needs training and test families")
    return families


def project(family):
    """Get mean-normalized species distances using the closest cross-copy pair."""
    groups = defaultdict(list)
    for index, label in enumerate(family.tree.taxa):
        groups[family.mapping[label]].append(index)
    matrix = family.tree.patristic_matrix()
    distances = {
        (a, b): min(matrix[i][j] for i in groups[a] for j in groups[b])
        for a, b in combinations(sorted(groups), 2)
    }
    scale = math.fsum(distances.values()) / len(distances)
    if not math.isfinite(scale) or scale <= 0:
        raise ValueError(f"{family.name}: undefined training-family mean distance")
    return {pair: value / scale for pair, value in distances.items()}


def newick(tree):
    return tree.as_string(schema="newick", suppress_rooting=True,
                          suppress_internal_node_labels=True).strip()


def relabel(source, labels):
    """Relabel parsed leaves, with no textual replacement of branch lengths."""
    if len(set(labels.values())) != len(labels):
        raise ValueError("tree relabelling needs unique destination labels")
    tree = dendropy.Tree.get(data=source, schema="newick", rooting="force-unrooted",
                             preserve_underscores=True)
    leaves = list(tree.leaf_node_iter())
    if {leaf.taxon.label for leaf in leaves} != set(labels) or len(leaves) != len(labels):
        raise ValueError("tree leaves disagree with the relabelling map")
    for leaf in leaves:
        leaf.taxon.label = labels[leaf.taxon.label]
    return newick(tree)


def neighbor_joining(species, pooled):
    """Infer an unrooted NJ tree with stable tie-breaking and clip negative limbs."""
    # Iterate ordered cluster IDs so tied Q scores and sums are reproducible.
    tree = dendropy.Tree(is_rooted=False)
    nodes = {
        index: dendropy.Node(taxon=tree.taxon_namespace.new_taxon(label=label))
        for index, label in enumerate(species)
    }
    distances = {
        a: {b: pooled[tuple(sorted((label, other)))] for b, other in enumerate(species) if a != b}
        for a, label in enumerate(species)
    }
    clipped = 0
    for joined in range(len(species), 2 * len(species) - 3):
        count = len(nodes)
        total = {node: math.fsum(distances[node][other] for other in nodes if other != node)
                 for node in nodes}
        a, b = min(combinations(nodes, 2),
                   key=lambda pair: (count - 2) * distances[pair[0]][pair[1]]
                   - total[pair[0]] - total[pair[1]])
        split = distances[a][b]
        length_a = (split + (total[a] - total[b]) / (count - 2)) / 2
        lengths = (length_a, split - length_a)
        parent = dendropy.Node()
        for child, length in zip((a, b), lengths):
            clipped += length < 0
            node = nodes.pop(child)
            node.edge.length = max(0.0, length)
            parent.add_child(node)
        distances[joined] = {}
        for other in nodes:
            distance = (distances[a][other] + distances[b][other] - split) / 2
            distances[joined][other] = distances[other][joined] = distance
        nodes[joined] = parent

    a, b, c = nodes
    for leaf, others in ((a, (b, c)), (b, (a, c)), (c, (a, b))):
        x, y = others
        length = (distances[leaf][x] + distances[leaf][y] - distances[x][y]) / 2
        clipped += length < 0
        nodes[leaf].edge.length = max(0.0, length)
        tree.seed_node.add_child(nodes[leaf])
    return newick(tree), clipped


def references(species, training):
    pairs = list(combinations(species, 2))
    projected = {family.name: project(family) for family in training}
    contributors = {
        pair: [name for name, values in projected.items() if pair in values]
        for pair in pairs
    }
    missing = [pair for pair, names in contributors.items() if not names]
    if missing:
        raise ValueError(f"training data leave {len(missing)} species pairs unsupported, "
                         f"including {missing[0]}")

    bootstrap_rng = random.Random(SEED)
    permutation_rng = random.Random(SEED + 1)
    inferred, permuted, samples, support, permutations, details = [], [], [], [], [], []
    names = list(projected)
    for index in range(1, N_REFERENCES + 1):
        for attempts in range(1, MAX_DRAWS + 1):
            counts = Counter(bootstrap_rng.choices(names, k=len(names)))
            support_count = {
                pair: sum(counts[name] for name in contributors[pair]) for pair in pairs
            }
            if all(support_count.values()):
                break
        else:
            raise ValueError(f"reference {index}: could not sample full pair coverage "
                             f"after {MAX_DRAWS} bootstrap draws")
        pooled = {
            pair: math.fsum(projected[name][pair] * counts[name]
                            for name in contributors[pair]) / support_count[pair]
            for pair in pairs
        }
        source, clipped = neighbor_joining(species, pooled)
        inferred.append(source)

        shuffled = species.copy()
        while shuffled == species:
            permutation_rng.shuffle(shuffled)
        labeling = dict(zip(species, shuffled))
        permuted.append(relabel(source, labeling))
        samples.extend((index, name, counts[name]) for name in names)
        support.extend(
            (index, *pair, len(contributors[pair]),
             sum(counts[name] > 0 for name in contributors[pair]), support_count[pair], pooled[pair])
            for pair in pairs
        )
        permutations.extend((index, label, labeling[label]) for label in species)
        details.append({
            "reference": index,
            "bootstrap_attempts": attempts,
            "unique_sampled_families": len(counts),
            "minimum_pair_draws": min(support_count.values()),
            "maximum_pair_draws": max(support_count.values()),
            "negative_edges_clipped": clipped,
        })
    return inferred, permuted, samples, support, permutations, details


def evaluate(species, testing, inferred, permuted):
    panels = {}
    for name, trees in (("inferred", inferred), ("permuted", permuted)):
        panel = TreeSpace("".join(trees), rooted=True)
        if set(panel.taxa) != set(species) or panel.ndistinct != N_REFERENCES:
            raise ValueError(f"{name} reference panel does not match its design")
        panels[name] = TreeAnalysis(panel)
    rows = []
    comparisons = defaultdict(list)
    for family in testing:
        # A multicopy family can use different copies for different species pairs.
        # A single-copy family can be relabelled consistently for split metrics.
        single = relabel(family.tree.newick, family.mapping) if family.single_copy else None
        scores = {}
        for panel, analysis in panels.items():
            values = analysis.compare(family.tree, metrics="patristic", normalize=True,
                                      gene_to_species=family.mapping, aggregation="min")
            if single:
                values.update(analysis.compare(single, metrics=("wrf", "kf"), normalize=True))
            scores[panel] = values
            for metric, vector in values.items():
                if len(vector) != N_REFERENCES or not all(math.isfinite(value) for value in vector):
                    raise ValueError(f"{family.name}: invalid {panel} {metric} scores")
                for index, value in enumerate(vector, start=1):
                    rows.append((family.name, len(set(family.mapping.values())), len(family.mapping),
                                 family.sites, panel, index, metric, value))
        for metric, inferred_scores in scores["inferred"].items():
            comparison = (min(inferred_scores), min(scores["permuted"][metric]))
            stratum = "single_copy" if family.single_copy else "multicopy"
            comparisons[metric, stratum].append(comparison)
            if metric == "patristic":
                comparisons[metric, "all"].append(comparison)
    return rows, comparisons


def summarise(comparisons):
    results = {}
    for (metric, stratum), pairs in sorted(comparisons.items()):
        inferred, permuted = zip(*pairs)
        differences = [control - value for value, control in pairs]
        ties = [math.isclose(value, control, rel_tol=1e-12, abs_tol=1e-12)
                for value, control in pairs]
        inferred_closer = sum(delta > 0 and not tie for delta, tie in zip(differences, ties))
        results.setdefault(metric, {})[stratum] = {
            "families": len(pairs),
            "median_best_inferred": median(inferred),
            "median_best_permuted": median(permuted),
            "median_paired_difference_permuted_minus_inferred": median(differences),
            "families_inferred_closer": inferred_closer,
            "families_tied": sum(ties),
            "families_permuted_closer": len(pairs) - inferred_closer - sum(ties),
        }
    return results


def describe(values):
    if not values:
        return {"min": None, "median": None, "max": None}
    return {"min": min(values), "median": median(values), "max": max(values)}


def coverage(testing):
    species_sets = [set(family.mapping.values()) for family in testing]
    overlaps = [len(a & b) for a, b in combinations(species_sets, 2)]
    below_five = sum(overlap < 5 for overlap in overlaps)
    return {
        "species_observed_per_test_family": describe([len(species) for species in species_sets]),
        "shared_species_per_test_family_pair": describe(overlaps),
        "test_family_pairs": len(overlaps),
        "pairs_sharing_fewer_than_five_species": below_five,
        "fraction_sharing_fewer_than_five_species": below_five / len(overlaps) if overlaps else None,
    }


def distinct_unrooted_topologies(references):
    trees = dendropy.TreeList.get(data="\n".join(references), schema="newick",
                                  rooting="force-unrooted")
    return len({
        frozenset(split.split_bitmask for split in tree.encode_bipartitions()
                  if not split.is_trivial())
        for tree in trees
    })


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trees", type=Path, required=True,
                        help="directory with one IQ-TREE Newick file <family>.nwk per family")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--families", type=Path, default=HERE / "families.tsv")
    parser.add_argument("--species", type=Path, default=HERE / "species.tsv")
    args = parser.parse_args()

    species = read_species(args.species)
    families = read_families(args.families, args.trees, set(species))
    training = [family for family in families if family.partition == "train"]
    testing = [family for family in families if family.partition == "test"]
    inferred, permuted, samples, support, permutations, details = references(species, training)
    rows, comparisons = evaluate(species, testing, inferred, permuted)
    summary = {
        "software": {"dendropy": version("dendropy"), "treesignal": version("treesignal")},
        "seed": SEED,
        "permutation_seed": SEED + 1,
        "training_families": len(training),
        "test_families": len(testing),
        "test_single_copy_families": sum(family.single_copy for family in testing),
        "test_multicopy_families": sum(not family.single_copy for family in testing),
        "species": len(species),
        "species_pairs": math.comb(len(species), 2),
        "coverage": coverage(testing),
        "reference_candidates_per_panel": N_REFERENCES,
        "inferred_distinct_unrooted_topologies": distinct_unrooted_topologies(inferred),
        "reference_details": details,
        "metrics": summarise(comparisons),
        "method": {
            "inferred": "Bootstrap training families with replacement, mean-normalize each "
                        "projected species distance matrix, average observed pairs, "
                        "and infer neighbour-joining references.",
            "permuted": "Apply one seeded nonidentity species-label permutation to each "
                        "inferred reference, preserving its unlabelled topology and edge lengths.",
            "patristic": "RMS difference on observed species pairs after independently "
                         "dividing each distance vector by its mean. Use minimum cross-copy paths.",
            "wrf_and_kf": "L1 and L2 split-length differences on the shared leaves after "
                          "independently dividing each induced tree's split lengths by their sum.",
            "comparison": "Compare each held-out family's minimum normalized distance "
                          "across each three-reference panel.",
        },
        "caveats": [
            "Projected cross-copy minima and pooled pair distances need not form a tree metric. "
            "Negative neighbour-joining limbs are clipped to zero and counted per reference.",
            "Bootstrap draws with unsupported pairs are rejected without distance imputation. "
            "Training families with incomplete coverage contribute only their observed pairs.",
            "Multicopy families contribute patristic scores only. Shared species sets vary across families.",
            "The paired summaries are descriptive for this panel, split and seed. "
            "The controls test species labelling and do not isolate branch lengths from topology.",
            "Training-derived reference lengths are dimensionless. "
            "Normalized metrics measure shape and do not estimate absolute substitution rates.",
        ],
    }
    output = args.output
    output.mkdir(parents=True, exist_ok=True)
    (output / "inferred_references.nwk").write_text("\n".join(inferred) + "\n", encoding="utf-8")
    (output / "permuted_references.nwk").write_text("\n".join(permuted) + "\n", encoding="utf-8")
    write_tsv(output / "reference_samples.tsv", ("reference", "family", "draw_count"), samples)
    write_tsv(output / "reference_pair_support.tsv",
              ("reference", "species_1", "species_2", "eligible_training_families",
               "sampled_unique_families", "sampled_draw_count", "pooled_distance"), support)
    write_tsv(output / "label_permutations.tsv", ("reference", "species", "permuted_species"),
              permutations)
    write_tsv(output / "tree_manifest.tsv", ("family", "partition", "tree_sha256"),
              ((family.name, family.partition, family.digest) for family in families))
    write_tsv(output / "scores.tsv", SCORE_FIELDS, rows)
    (output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
