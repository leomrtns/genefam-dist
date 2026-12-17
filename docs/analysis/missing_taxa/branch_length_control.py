# Copyright (C) 2026 Leonardo de Oliveira Martins
# SPDX-License-Identifier: MIT

"""Check branch-length sensitivity when topology and species are held fixed."""

import argparse
import csv
import json
from pathlib import Path
import random

import numpy as np
from treesignal import TreeAnalysis

from missing_taxa import SPECIES, as_newick, make_species_tree, parse_newick


METRICS = ('topology', 'patristic', 'wrf', 'kf')


def length_profile(topology, side):
    tree = parse_newick(topology)
    for node in tree.seed_node.child_nodes()[side].preorder_iter():
        node.edge.length *= 3.0
    return as_newick(tree)


def run(output, seed):
    output.mkdir(parents=True, exist_ok=True)
    topology, _ = make_species_tree(SPECIES, 1.0)
    profiles = [length_profile(topology + ';', side) for side in range(2)]
    rng = random.Random(seed)
    analyzer = TreeAnalysis(''.join(profiles))
    gene_trees = []
    rows = []
    count = 20
    profile_labels = np.repeat(np.arange(2), count)
    values = {name: [] for name in METRICS}
    for family, label in enumerate(profile_labels, start=1):
        gene = parse_newick(profiles[label])
        overall_scale = rng.lognormvariate(0.0, 0.7)
        for node in gene.preorder_node_iter():
            if node is not gene.seed_node:
                node.edge.length *= overall_scale * rng.lognormvariate(0.0, 0.12)
        newick = as_newick(gene)
        gene_trees.append(newick)
        scores = analyzer.compare(newick, metrics=METRICS, normalize=True)
        for metric in METRICS:
            values[metric].append(scores[metric])
            if metric != 'topology':
                for reference, score in enumerate(scores[metric], start=1):
                    rows.append((family, label + 1, metric, reference, score))
    if np.any(np.asarray(values['topology'])):
        raise RuntimeError('the fixed-topology control unexpectedly changed topology scores')
    summary = {'seed': seed, 'genes_per_profile': count, 'all_topology_scores_zero': True}
    for metric in METRICS[1:]:
        scores = np.asarray(values[metric])
        summary[f'{metric}_strict_nearest_profile_accuracy'] = float(np.mean(
            scores[np.arange(len(scores)), profile_labels] < scores[np.arange(len(scores)), 1 - profile_labels]))
    (output / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    (output / 'profile_references.nwk').write_text('\n'.join(profiles) + '\n')
    (output / 'gene_trees.nwk').write_text('\n'.join(gene_trees) + '\n')
    with (output / 'scores.tsv').open('w', newline='') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(('family', 'length_profile', 'metric', 'reference', 'normalized_distance'))
        writer.writerows(rows)
    print(json.dumps(summary, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('branch_length_control_results'))
    parser.add_argument('--seed', type=int, default=61251)
    args = parser.parse_args()
    run(args.output, args.seed)


if __name__ == '__main__':
    main()
