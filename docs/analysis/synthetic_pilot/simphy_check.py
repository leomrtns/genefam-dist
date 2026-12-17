# Copyright (C) 2026 Leonardo de Oliveira Martins
# SPDX-License-Identifier: MIT

from collections import Counter
from pathlib import Path
import csv
import json
import math

import dendropy
from treesignal import TreeAnalysis, TreeSpace

root = Path(__file__).parent / 'simphy-demo'
dirs = sorted(p for p in root.iterdir() if p.is_dir())


def parse(path):
    return dendropy.Tree.get(path=str(path), schema='newick', preserve_underscores=True,
                             rooting='force-rooted')


def serialize(tree):
    return tree.as_string(schema='newick', suppress_rooting=True,
                          unquoted_underscores=True).strip()


refs = []
for directory in dirs:
    t = parse(directory / 's_tree.trees')
    for leaf in t.leaf_node_iter():
        leaf.taxon.label = f'S{int(leaf.taxon.label):02d}'
    refs.append(serialize(t))
reference_space = TreeSpace(''.join(refs), rooted=True)
runner = TreeAnalysis(reference_space)
score_rows = []
events = Counter()
excluded = []
for directory in dirs:
    for path in sorted(directory.glob('g_trees*.trees')):
        tree = parse(path)
        mapping = {}
        for leaf in tree.leaf_node_iter():
            species, locus, sample = leaf.taxon.label.split('_')
            species = f'S{int(species):02d}'
            gene_copy = f'{species}_{locus}_{sample}'
            leaf.taxon.label = gene_copy
            mapping[gene_copy] = species
        if len(set(mapping.values())) < 4:
            excluded.append({"replicate": directory.name, "family": path.name,
                             "species_count": len(set(mapping.values()))})
            continue
        serial = serialize(tree)
        topology = runner.compare(serial, metrics='topology', normalize=True)['topology']
        patristic = runner.compare(serial, metrics='patristic', normalize=True,
                                   gene_to_species=mapping)['patristic']
        assert len(topology) == 6 * len(refs) and len(patristic) == len(refs)
        assert all(math.isfinite(v) for v in (*topology, *patristic))
        for i in range(len(refs)):
            score_rows.append((directory.name, path.name, i + 1, len(mapping), len(set(mapping.values())),
                               *topology[i*6: (i+1)*6], patristic[i]))
    for path in directory.glob('*.mapsl'):
        with path.open() as stream:
            events.update(row['Lt_event'] for row in csv.DictReader(stream, delimiter='\t'))

with (root / 'spectra.tsv').open('w') as stream:
    writer = csv.writer(stream, delimiter='\t')
    writer.writerow(('replicate', 'family', 'reference', 'gene_copies', 'species_count',
                     'duplication', 'loss', 'deep_coalescence', 'rf', 'hdist', 'spr', 'patristic'))
    writer.writerows(score_rows)
report = {'n_genes': len(score_rows) // len(refs), 'n_references': len(refs),
          'n_families_with_multiple_copies_or_samples_per_species': sum(
              row[3] > row[4] for row in score_rows) // len(refs),
          'events_in_locus_mappings': dict(events), 'all_distances_finite': True,
          'excluded_under_four_species': excluded}
(root / 'summary.json').write_text(json.dumps(report, indent=2) + '\n')
print(json.dumps(report, indent=2))
