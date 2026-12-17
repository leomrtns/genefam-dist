# Copyright (C) 2026 Leonardo de Oliveira Martins
# SPDX-License-Identifier: MIT

from itertools import combinations
from pathlib import Path
import json
import re

import dendropy
import numpy as np
from treesignal import TreeAnalysis, TreeSpace

here = Path(__file__).parent
fit = here / 'reference-fit'
outputs = here / 'pilot-results'
mapping = {name: f'SP{i:03d}' for i, name in enumerate('ABCDEFGHIJKL', 1)}


def relabel(text):
    return re.sub(r'(?<=[(,])[A-L](?=:)', lambda match: mapping[match.group()], text.strip())


def read_space(path):
    trees = dendropy.TreeList.get(path=str(path), schema='nexus')
    return ''.join(tree.as_string(schema='newick', suppress_rooting=True).strip() for tree in trees)


def rf_values(text, engine):
    return engine.compare(text, metrics='topology', normalize=True)['topology'][3::6]


truth = relabel((outputs / 'mixed_references.nwk').read_text().splitlines()[0])
heldout = [relabel(path.read_text()) for path in sorted((fit / 'test').glob('*.nwk'))]
random_references = [relabel(line) for line in (outputs / 'decoy_only_references.nwk').read_text().splitlines()]
decoys = TreeAnalysis(TreeSpace(''.join(random_references), rooted=False))
decoy_distances = np.array([rf_values(gene, decoys) for gene in heldout])
summary = {}
for name in ('patristic', 'best_trees'):
    path = fit / f'{name}.tre'
    if not path.read_text().rstrip().endswith('End;'):
        continue
    hypotheses = TreeSpace(read_space(path), rooted=False)
    comparator = TreeAnalysis(hypotheses)
    rf_truth = rf_values(truth, comparator)
    heldout_rf = np.array([rf_values(gene, comparator) for gene in heldout])
    if hypotheses.ndistinct <= decoy_distances.shape[1]:
        random_panel_scores = [np.median(decoy_distances[:, panel].min(axis=1))
                               for panel in combinations(range(decoy_distances.shape[1]), hypotheses.ndistinct)]
        equal_size_decoy_summary = [float(v) for v in np.quantile(random_panel_scores, (0, 0.5, 1))]
    else:
        equal_size_decoy_summary = None
    summary[name] = {'distinct_unrooted_topologies': hypotheses.ndistinct,
                     'rf_distances_to_generating_tree': sorted(rf_truth),
                     'n_heldout_loci': len(heldout),
                     'median_heldout_locus_rf_to_closest_reference': float(np.median(heldout_rf.min(axis=1))),
                     'equal_size_decoys_median_heldout_locus_rf_to_closest_reference_min_median_max':
                     equal_size_decoy_summary}
    (fit / f'{name}_unrooted_refs.nwk').write_text(hypotheses.newick + '\n')
print(json.dumps(summary, indent=2))
(fit / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
