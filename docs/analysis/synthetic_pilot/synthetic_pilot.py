# Copyright (C) 2026 Leonardo de Oliveira Martins
# SPDX-License-Identifier: MIT

from pathlib import Path
import csv
import json
import random

import dendropy
from dendropy.model import coalescent
import numpy as np
from sklearn.decomposition import PCA
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold, cross_val_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from treesignal import TreeAnalysis, TreeSpace, generate_references
from treesignal import lowlevel_randomise_trees_with_spr_string

OUT = Path(__file__).parent / 'pilot-results'
OUT.mkdir(exist_ok=True)
SEED = 61251
SPECIES = tuple('ABCDEFGHIJKL')
TRUTH = (
    '(((A:2,B:2):3,(C:2,D:2):3):5,(((E:2,F:2):2,(G:2,H:2):2):2,((I:2,J:2):2,(K:2,L:2):2):2):4);',
    '(((A:2,E:2):3,(I:2,C:2):3):5,(((B:2,F:2):2,(J:2,D:2):2):2,((G:2,K:2):2,(H:2,L:2):2):2):4);',
    '(((A:2,D:2):3,(G:2,J:2):3):5,(((B:2,E:2):2,(H:2,K:2):2):2,((C:2,F:2):2,(I:2,L:2):2):2):4);',
)


def parse(newick):
    return dendropy.Tree.get(data=newick, schema='newick', preserve_underscores=True,
                             rooting='force-rooted')


def newick(tree):
    return tree.as_string(schema='newick', suppress_rooting=True,
                          unquoted_underscores=True).strip()


def unit_lengths(source):
    tree = parse(source)
    for node in tree.preorder_node_iter():
        node.edge.length = None if node is tree.seed_node else 1.0
    for child in tree.seed_node.child_node_iter():
        child.edge.length = 0.5
    return newick(tree)


def one_nni(source):
    tree = parse(source)
    parent = tree.seed_node.child_nodes()[0]
    sister, moved = parent.child_nodes()
    left = sister.child_nodes()[0]
    parent.remove_child(moved)
    sister.remove_child(left)
    parent.add_child(left)
    sister.add_child(moved)
    return newick(tree)


def topology_rf(gene, references):
    topology = TreeAnalysis(references).compare(gene, metrics='topology', normalize=True)
    return np.array(topology['topology'][3::6])


def gene_tree(reference, rng, double_first=False):
    species = parse(reference)
    count = [2 if double_first and taxon.label == 'A' else 1 for taxon in species.taxon_namespace]
    mapping = dendropy.TaxonNamespaceMapping.create_contained_taxon_mapping(
        species.taxon_namespace, count,
        contained_taxon_label_fn=lambda taxon, idx: (
            f'{taxon.label}_copy{idx}' if double_first else taxon.label))
    gene = coalescent.contained_coalescent_tree(species, mapping, default_pop_size=1, rng=rng)
    gene.seed_node.edge.length = None
    return newick(gene), {gene_taxon.label: species_taxon.label
                          for gene_taxon, species_taxon in mapping.items()}


def signatures(genes, references):
    analysis = TreeAnalysis(''.join(references))
    metrics = ('topology', 'patristic', 'wrf', 'kf')
    scores = [analysis.compare(gene, metrics=metrics, normalize=True) for gene in genes]
    return {metric: np.array([values[metric] for values in scores]) for metric in metrics}


def cross_validated_accuracy(x, classes):
    cv = StratifiedKFold(n_splits=4, shuffle=True, random_state=SEED)
    estimator = make_pipeline(StandardScaler(), LogisticRegression(max_iter=500))
    return cross_val_score(estimator, x, classes, scoring='balanced_accuracy', cv=cv).mean()


def comparison(scores, classes):
    return {'rf': cross_validated_accuracy(scores['topology'][:, 3::6], classes),
            'topology': cross_validated_accuracy(scores['topology'], classes),
            **{m: cross_validated_accuracy(scores[m], classes) for m in ('patristic', 'wrf', 'kf')},
            'combined': cross_validated_accuracy(np.hstack(list(scores.values())), classes)}


rng = random.Random(SEED)
planted_unit = [unit_lengths(t) for t in TRUTH]
near = [one_nni(t) for t in planted_unit]
near_rf = [topology_rf(g, r)[0] for g, r in zip(near, planted_unit)]
assert all(0 < distance < 0.5 for distance in near_rf)
decoys = []
seed = SEED
while len(decoys) < 18:
    candidate = generate_references(SPECIES, count=1, seed=seed).newick.strip()
    seed += 1
    if np.min(topology_rf(candidate, ''.join(planted_unit))) >= 0.5 and (
            not decoys or np.min(topology_rf(candidate, ''.join(decoys))) > 0):
        decoys.append(candidate)
# Unit-length truth, nearest neighbours and distant controls keep lengths fixed
# across all references here. Only the reference topologies are changed.
reference_sets = {'mixed': planted_unit + near + decoys[:12], 'decoy_only': decoys}
for name, trees in reference_sets.items():
    assert TreeSpace(''.join(trees)).ndistinct == 18
    (OUT / f'{name}_references.nwk').write_text('\n'.join(trees) + '\n')
legacy_neighbours = lowlevel_randomise_trees_with_spr_string(TRUTH[0], n_copies=6, n_spr=1)
legacy_panel = TreeSpace(legacy_neighbours, rooted=True)
assert legacy_panel.ndistinct > 1
(OUT / 'native_spr_neighbours.nwk').write_text(legacy_panel.newick + '\n')

per_group = 20
classes = np.repeat(np.arange(len(TRUTH)), per_group)
genes = [gene_tree(TRUTH[group], rng)[0] for group in classes]
(OUT / 'simulated_genes.nwk').write_text('\n'.join(genes) + '\n')
(OUT / 'simulated_genes_labels.tsv').write_text('line\tgroup\n' + ''.join(
    f'{i}\t{group + 1}\n' for i, group in enumerate(classes, 1)))
score_sets = {name: signatures(genes, refs) for name, refs in reference_sets.items()}
for name, scores in score_sets.items():
    with (OUT / f'{name}_spectra.tsv').open('w') as out:
        writer = csv.writer(out, delimiter='\t')
        metrics = ('duplication', 'loss', 'deep_coalescence', 'rf', 'hdist', 'spr', 'patristic', 'wrf', 'kf')
        writer.writerow(('gene', 'group', *(f'{ref+1}:{m}' for ref in range(18) for m in metrics)))
        for i, group in enumerate(classes):
            features = np.column_stack((scores['topology'][i].reshape(-1, 6),
                                        scores['patristic'][i], scores['wrf'][i], scores['kf'][i]))
            writer.writerow((i+1, group+1, *features.ravel()))
rf_mixed = score_sets['mixed']['topology'][:, 3::6]
index = np.arange(len(genes))
planted_rf = rf_mixed[index, classes]
near_rf_obs = rf_mixed[index, classes + 3]
min_decoy_rf = rf_mixed[:, 6:].min(axis=1)
multicopy_gene, multicopy_mapping = gene_tree(TRUTH[0], rng, double_first=True)
multicopy_score = TreeAnalysis(''.join(planted_unit)).compare(multicopy_gene, metrics='patristic',
                                                              normalize=True,
                                                              gene_to_species=multicopy_mapping)
results = {
    'seed': SEED,
    'groups': len(TRUTH),
    'gene_trees_per_group': per_group,
    'n_taxa': len(SPECIES),
    'native_spr_output_unique_including_start': legacy_panel.ndistinct,
    'reference_normalized_rf_one_nni_from_planted': near_rf,
    'balanced_accuracy_by_feature_set': {name: comparison(scores, classes)
                                         for name, scores in score_sets.items()},
    'median_normalized_rf': {'matching_true': float(np.median(planted_rf)),
                             'matching_neighbour': float(np.median(near_rf_obs)),
                             'best_of_12_distant_decoys': float(np.median(min_decoy_rf))},
    'matching_true_beats_best_of_12_distant_decoys': int(np.sum(planted_rf < min_decoy_rf)),
    'matching_true_has_minimum_rf_among_18': int(np.sum(planted_rf == rf_mixed.min(axis=1))),
    'sampled_two_lineages_in_one_species_patristic': multicopy_score['patristic'],
}
def length_template(which):
    tree = parse(planted_unit[0])
    subtree = tree.seed_node.child_nodes()[which]
    for node in subtree.preorder_iter():
        node.edge.length *= 3.0
    return newick(tree)


length_refs = [length_template(0), length_template(1)]
length_classes = np.repeat(np.arange(2), per_group)
length_genes = []
for group in length_classes:
    gene = parse(length_refs[group])
    scale = rng.lognormvariate(0.0, 0.7)
    for node in gene.preorder_node_iter():
        if node is not gene.seed_node:
            node.edge.length *= scale * rng.lognormvariate(0.0, 0.12)
    length_genes.append(newick(gene))
length_scores = signatures(length_genes, length_refs)
assert np.all(length_scores['topology'] == 0.0)
results['same_topology_length_only_control_balanced_accuracy'] = comparison(length_scores, length_classes)
(OUT / 'length_control_references.nwk').write_text('\n'.join(length_refs) + '\n')
(OUT / 'length_control_genes.nwk').write_text('\n'.join(length_genes) + '\n')
(OUT / 'summary.json').write_text(json.dumps(results, indent=2) + '\n')
print(json.dumps(results, indent=2))

fig, axs = plt.subplots(2, 2, figsize=(10, 7), layout='constrained')
colors = ['#0072b2', '#d55e00', '#009e73']
for ax, key in zip(axs[0], ('mixed', 'decoy_only')):
    components = PCA(n_components=2).fit_transform(score_sets[key]['topology'][:, 3::6])
    for group in np.unique(classes):
        ax.scatter(*components[classes == group].T, color=colors[group], alpha=0.67,
                   s=24, label=f'Generating tree {group + 1}')
    ax.set_title('True, neighbouring and distant references' if key == 'mixed'
                 else 'Distant references only')
    ax.set_xlabel('RF spectrum PC 1')
    ax.set_ylabel('RF spectrum PC 2')
axs[0, 0].legend(loc='best', frameon=False, fontsize=8)
ax = axs[1, 0]
ax.boxplot((planted_rf, near_rf_obs, min_decoy_rf), tick_labels=('Generating tree', 'One NNI away', 'Closest decoy'))
ax.set_title('Distance to references for each simulated family')
ax.set_ylabel('Normalized RF')
ax = axs[1, 1]
for group in np.unique(length_classes):
    ax.scatter(*length_scores['patristic'][length_classes == group].T, color=colors[group],
               alpha=0.67, s=24, label=f'Length profile {group + 1}')
ax.set_title('Shared topology with different branch lengths')
ax.set_xlabel('Normalized patristic RMS to reference 1')
ax.set_ylabel('Normalized patristic RMS to reference 2')
ax.legend(loc='best', frameon=False, fontsize=8)
fig.savefig(OUT / 'synthetic_pilot.png', dpi=170)
fig.savefig(OUT / 'synthetic_pilot.pdf')
