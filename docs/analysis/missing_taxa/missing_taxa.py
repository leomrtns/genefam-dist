# Copyright (C) 2026 Leonardo de Oliveira Martins
# SPDX-License-Identifier: MIT

"""Compare direct and reference-spectrum topology distances after known taxon loss."""

import argparse
import csv
import json
from importlib.metadata import version
from itertools import combinations
import math
from pathlib import Path
import random
import sys

import dendropy
from dendropy.model import coalescent
from dendropy.calculate import treecompare
import numpy as np
from scipy.spatial.distance import pdist
from scipy.stats import rankdata, spearmanr
from treesignal import TreeAnalysis, generate_references


SPECIES = tuple(f'SP{i:03d}' for i in range(1, 25))
BIT = {species: 1 << i for i, species in enumerate(SPECIES)}
FULL_MASK = (1 << len(SPECIES)) - 1
METRICS = ('duplication', 'loss', 'deep_coalescence', 'rf', 'hdist', 'spr')
RF_COLUMN = METRICS.index('rf')
N_REFERENCES = 18
MASK_SIZES = (24, 18, 12, 8, 6)
OVERLAP_CUTOFFS = (4, 6, 8)
DIRECT = 'direct_rf'
MIXED_RF = 'mixed_rf_spectrum'
COMMON_RF = 'mixed_rf_spectrum_restricted_to_pair_overlap'
MIXED_ALL = 'mixed_six_metric_spectrum'
DECOYS_RF = 'decoy_rf_spectrum'
DECOYS_ALL = 'decoy_six_metric_spectrum'
METHODS = (DIRECT, MIXED_RF, COMMON_RF, MIXED_ALL, DECOYS_RF, DECOYS_ALL)
OUTPUT_COLUMNS = (
    'batch', 'mask_mode', 'mask_replicate', 'species_per_gene', 'minimum_taxa',
    'n_genes', 'n_pairs', 'mean_pair_overlap', 'spectral_gene_coverage',
    'direct_pair_coverage', 'method_pair_coverage', 'common_pair_coverage',
    'n_common_pairs', 'n_same_history', 'n_different_history', 'method',
    'spearman_complete_rf', 'spearman_complete_same_method', 'same_history_auc',
    'same_history_auc_when_available',
)
SUMMARY_METRICS = (
    'mean_pair_overlap', 'spectral_gene_coverage', 'direct_pair_coverage',
    'method_pair_coverage', 'common_pair_coverage', 'n_common_pairs',
    'spearman_complete_rf', 'spearman_complete_same_method', 'same_history_auc',
    'same_history_auc_when_available',
)


def parse_newick(text):
    return dendropy.Tree.get(data=text, schema='newick', preserve_underscores=True,
                             rooting='force-rooted')


def as_newick(tree, *, topology_only=False):
    return tree.as_string(schema='newick', suppress_rooting=True,
                          suppress_edge_lengths=topology_only,
                          unquoted_underscores=True).strip()


def make_species_tree(taxa, branch_scale):
    """Build an ultrametric binary species tree in coalescent population units."""
    if len(taxa) == 1:
        return taxa[0], 0
    midpoint = len(taxa) // 2
    left, left_height = make_species_tree(taxa[:midpoint], branch_scale)
    right, right_height = make_species_tree(taxa[midpoint:], branch_scale)
    height = max(left_height, right_height) + 1
    return (f'({left}:{branch_scale * (height-left_height):.12g},'
            f'{right}:{branch_scale * (height-right_height):.12g})'), height


def unrooted_edge_masks(tree):
    """Return one side of every split from leaf bitmasks in a fixed label order."""
    masks = {}
    for node in tree.postorder_node_iter():
        if node.is_leaf():
            masks[node] = BIT[node.taxon.label]
        else:
            masks[node] = sum(masks[child] for child in node.child_node_iter())
    return tuple(masks[node] for node in tree.preorder_internal_node_iter()
                 if node is not tree.seed_node)


def project_splits(edge_masks, taxa_mask):
    """Restrict splits to retained taxa, collapse duplicates, discard trivial splits."""
    splits = set()
    for edge in edge_masks:
        side = edge & taxa_mask
        other = taxa_mask ^ side
        if side.bit_count() >= 2 and other.bit_count() >= 2:
            splits.add(min(side, other))
    return splits


def normalized_rf(left, right, taxa_mask):
    """Compute unrooted RF divided by the binary maximum on shared taxa."""
    size = taxa_mask.bit_count()
    if size < 4:
        return math.nan
    return len(project_splits(left, taxa_mask) ^ project_splits(right, taxa_mask)) / (2 * (size - 3))


def validate_rf_oracle(first, second):
    """Check the split projection against physically pruned DendroPy trees."""
    from_masks = []
    from_trees = []
    for labels in (SPECIES, SPECIES[::2], SPECIES[::6]):
        masks = sum(BIT[label] for label in labels)
        from_masks.append(normalized_rf(unrooted_edge_masks(first), unrooted_edge_masks(second), masks))
        namespace = dendropy.TaxonNamespace()
        induced = [dendropy.Tree.get(
            data=as_newick(tree.extract_tree_with_taxa_labels(labels=labels), topology_only=True),
            schema='newick', rooting='force-unrooted', taxon_namespace=namespace)
            for tree in (first, second)]
        from_trees.append(treecompare.symmetric_difference(*induced) / (2 * (len(labels) - 3)))
    np.testing.assert_array_equal(from_masks, from_trees)


def one_nni(tree):
    """Swap subtrees across one internal edge, keeping the original root."""
    neighbour = tree.clone(depth=1)
    parent = neighbour.seed_node.child_nodes()[0]
    inner, moved = parent.child_nodes()
    outer = inner.child_nodes()[0]
    inner.remove_child(outer)
    parent.remove_child(moved)
    inner.add_child(moved)
    parent.add_child(outer)
    return neighbour


def build_reference_panels(rng, branch_scale):
    true_trees = []
    true_masks = []
    for _ in range(3):
        labels = list(SPECIES)
        rng.shuffle(labels)
        tree, _ = make_species_tree(labels, branch_scale)
        tree = parse_newick(tree + ';')
        true_trees.append(tree)
        true_masks.append(unrooted_edge_masks(tree))
    near = [one_nni(tree) for tree in true_trees]
    near_masks = [unrooted_edge_masks(tree) for tree in near]
    for true, neighbour in zip(true_masks, near_masks):
        if normalized_rf(true, neighbour, FULL_MASK) != 1 / (len(SPECIES) - 3):
            raise RuntimeError('the local candidate should differ by exactly one split')
    decoys = []
    decoy_masks = []
    seed = rng.randrange(1, 2**31 - 1)
    for candidate_seed in range(seed, seed + 1000):
        candidate = parse_newick(generate_references(SPECIES, count=1, seed=candidate_seed).newick)
        masks = unrooted_edge_masks(candidate)
        if any(normalized_rf(masks, truth, FULL_MASK) < 0.5 for truth in true_masks):
            continue
        if any(normalized_rf(masks, decoy, FULL_MASK) == 0 for decoy in decoy_masks):
            continue
        decoys.append(candidate)
        decoy_masks.append(masks)
        if len(decoys) == N_REFERENCES:
            break
    if len(decoys) != N_REFERENCES:
        raise RuntimeError('could not construct the requested distant-reference panel')
    mixed = true_trees + near + decoys[:N_REFERENCES - len(true_trees) - len(near)]
    return true_trees, {'mixed': mixed, 'decoy': decoys}


def simulate_genes(true_trees, n_per_history, rng):
    genes = []
    classes = []
    for history, reference in enumerate(true_trees, start=1):
        mapping = dendropy.TaxonNamespaceMapping.create_contained_taxon_mapping(
            reference.taxon_namespace, 1,
            contained_taxon_label_fn=lambda taxon, _: taxon.label)
        for _ in range(n_per_history):
            gene = coalescent.contained_coalescent_tree(reference, mapping, default_pop_size=1, rng=rng)
            gene.seed_node.edge.length = None
            genes.append(gene)
            classes.append(history)
    return genes, np.asarray(classes)


def spectral_distances(genes, taxa_sets, analyzers):
    newicks = [as_newick(gene.extract_tree_with_taxa_labels(labels=taxa), topology_only=True)
               if len(taxa) < len(SPECIES) else as_newick(gene, topology_only=True)
               for gene, taxa in zip(genes, taxa_sets)]
    matrices = {}
    gene_valid = np.ones(len(genes), dtype=bool)
    for label, analyzer in analyzers.items():
        rows = [analyzer.compare(gene, metrics='topology', normalize=True)['topology']
                for gene in newicks]
        features = np.asarray(rows).reshape(len(newicks), N_REFERENCES, len(METRICS))
        valid = np.all(np.isfinite(features) & (features >= 0), axis=(1, 2))
        gene_valid &= valid
        features[~valid] = np.nan
        matrices[f'{label}_rf_spectrum'] = pdist(features[:, :, RF_COLUMN]) / math.sqrt(N_REFERENCES)
        matrices[f'{label}_six_metric_spectrum'] = pdist(features.reshape(len(newicks), -1)) / math.sqrt(
            N_REFERENCES * len(METRICS))
    return matrices, gene_valid


def auc(same, distances):
    n_same = int(same.sum())
    n_different = len(same) - n_same
    if not n_same or not n_different:
        return math.nan
    ranks = rankdata(-distances)
    return float((ranks[same].sum() - n_same * (n_same + 1) / 2) / (n_same * n_different))


def spearman(left, right):
    if len(left) < 3 or min(np.ptp(left), np.ptp(right)) == 0:
        return math.nan
    return float(spearmanr(left, right).statistic)


def pair_restricted_rf_spectrum(left_splits, right_splits, reference_splits, intersection):
    """Bridge control using the same intersection for both genes and every reference."""
    size = intersection.bit_count()
    if size < 4:
        return math.nan
    left = project_splits(left_splits, intersection)
    right = project_splits(right_splits, intersection)
    total_sq = 0
    for split_masks in reference_splits:
        reference = project_splits(split_masks, intersection)
        difference = len(left ^ reference) - len(right ^ reference)
        total_sq += difference**2
    return math.sqrt(total_sq / len(reference_splits)) / (2 * (size - 3))


def compare_pairs(batch, mode, repeat, taxa_sets, split_masks, analyzers, mixed_splits, full, pairs, same):
    n_genes = len(taxa_sets)
    n_taxa = len(taxa_sets[0])
    taxon_masks = [sum(BIT[label] for label in taxa) for taxa in taxa_sets]
    intersection = [taxon_masks[i] & taxon_masks[j] for i, j in pairs]
    overlaps = np.array([m.bit_count() for m in intersection])
    direct = np.array([normalized_rf(split_masks[i], split_masks[j], mask)
                       for (i, j), mask in zip(pairs, intersection)])
    matrices, gene_valid = spectral_distances(batch['genes'], taxa_sets, analyzers)
    matrices[DIRECT] = direct
    if mode != 'independent':
        matrices[COMMON_RF] = matrices[MIXED_RF]
    else:
        matrices[COMMON_RF] = np.array([
            pair_restricted_rf_spectrum(split_masks[i], split_masks[j], mixed_splits, mask)
            for (i, j), mask in zip(pairs, intersection)
        ])
    spectral_pair_valid = np.logical_and.reduce([
        np.isfinite(matrices[name]) for name in (MIXED_RF, MIXED_ALL, DECOYS_RF, DECOYS_ALL)
    ])
    for cutoff in OVERLAP_CUTOFFS:
        direct_valid = (overlaps >= cutoff) & np.isfinite(direct)
        spectral_valid = (n_taxa >= cutoff) & spectral_pair_valid
        common = direct_valid & spectral_valid & np.isfinite(matrices[COMMON_RF])
        for name in METHODS:
            distances = matrices[name]
            if name in (DIRECT, COMMON_RF):
                method_valid = direct_valid & np.isfinite(distances)
            else:
                method_valid = (n_taxa >= cutoff) & np.isfinite(distances)
            ids = same[common]
            yield {
                'batch': batch['number'], 'mask_mode': mode, 'mask_replicate': repeat,
                'species_per_gene': n_taxa, 'minimum_taxa': cutoff, 'n_genes': n_genes,
                'n_pairs': len(pairs), 'mean_pair_overlap': overlaps.mean(),
                'spectral_gene_coverage': float(gene_valid.mean()) if n_taxa >= cutoff else 0.0,
                'direct_pair_coverage': direct_valid.mean(), 'method_pair_coverage': method_valid.mean(),
                'common_pair_coverage': common.mean(), 'n_common_pairs': int(common.sum()),
                'n_same_history': int(ids.sum()), 'n_different_history': len(ids) - int(ids.sum()),
                'method': name, 'spearman_complete_rf': spearman(distances[common], full[DIRECT][common]),
                'spearman_complete_same_method': spearman(distances[common], full[name][common]),
                'same_history_auc': auc(ids, distances[common]),
                'same_history_auc_when_available': auc(same[method_valid], distances[method_valid]),
            }


def write_tsv(path, columns, rows):
    with path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, columns, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def summarize(rows):
    groups = {}
    for row in rows:
        key = tuple(row[field] for field in ('mask_mode', 'species_per_gene', 'minimum_taxa', 'method'))
        groups.setdefault(key, []).append(row)
    summary = []
    for key, sample in sorted(groups.items()):
        result = dict(zip(('mask_mode', 'species_per_gene', 'minimum_taxa', 'method'), key))
        result['replicates'] = len(sample)
        for metric in SUMMARY_METRICS:
            values = [float(row[metric]) for row in sample if math.isfinite(row[metric])]
            result[f'{metric}_n'] = len(values)
            quantiles = np.quantile(values, (0.1, 0.5, 0.9)) if values else [math.nan] * 3
            for quantile, value in zip(('p10', 'median', 'p90'), quantiles):
                result[f'{metric}_{quantile}'] = value
        summary.append(result)
    return summary


def figure(summary, output):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    shown = (DIRECT, MIXED_RF, COMMON_RF, DECOYS_RF)
    names = ('Direct RF', 'Mixed panel, RF', 'Mixed panel, RF on pair intersection', 'Decoy panel, RF')
    colours = ('#222222', '#0072b2', '#a653a8', '#d55e00')
    fig, axs = plt.subplots(2, 2, figsize=(10.5, 7.4), layout='constrained')
    panels = (
        ('method_pair_coverage', 'Available family pairs', 'Fraction of all pairs'),
        ('spearman_complete_rf', 'Agreement with complete-data RF', 'Spearman rank correlation'),
        ('same_history_auc', 'Discrimination on shared valid pairs', 'Same-history ROC AUC'),
        ('same_history_auc_when_available', 'Discrimination on each method’s valid pairs', 'Same-history ROC AUC'),
    )
    for axis, (metric, title, ylabel) in zip(axs.flat, panels):
        for name, legend, colour in zip(shown, names, colours):
            points = [row for row in summary if row['mask_mode'] in {'independent', 'complete'}
                      and row['minimum_taxa'] == 4 and row['method'] == name]
            points.sort(key=lambda row: row['species_per_gene'])
            x = [row['species_per_gene'] for row in points]
            y = [row[f'{metric}_median'] for row in points]
            p10 = [row[f'{metric}_p10'] for row in points]
            p90 = [row[f'{metric}_p90'] for row in points]
            axis.plot(x, y, 'o-', label=legend, color=colour, markersize=4)
            axis.fill_between(x, p10, p90, color=colour, alpha=0.13)
        axis.set_title(title)
        axis.set_xlabel('Species retained per gene tree (of 24)')
        axis.set_ylabel(ylabel)
        axis.set_xticks(sorted(MASK_SIZES))
        axis.grid(alpha=0.16)
    axs[0, 0].legend(loc='lower right', fontsize=8, frameon=False)
    fig.savefig(output / 'missing_taxa.pdf')
    fig.savefig(output / 'missing_taxa.png', dpi=175)
    plt.close(fig)


def run(args):
    output = args.output
    output.mkdir(parents=True, exist_ok=True)
    rows = []
    settings = vars(args).copy()
    settings['output'] = str(output)
    settings['minimum_taxa'] = OVERLAP_CUTOFFS
    settings['retained_taxa'] = MASK_SIZES
    settings['species'] = SPECIES
    settings['python'] = sys.version.split()[0]
    settings['treesignal_version'] = version('treesignal')
    (output / 'settings.json').write_text(json.dumps(settings, indent=2) + '\n')
    for batch_id in range(1, args.batches + 1):
        seed = args.seed + 10_000 * batch_id
        batch_dir = output / f'batch_{batch_id:02d}'
        batch_dir.mkdir(exist_ok=True)
        true, panels = build_reference_panels(random.Random(seed), args.branch_scale)
        genes, classes = simulate_genes(true, args.genes_per_history, random.Random(seed + 1))
        validate_rf_oracle(genes[0], genes[-1])
        split_masks = [unrooted_edge_masks(gene) for gene in genes]
        pairs = list(combinations(range(len(genes)), 2))
        same = np.array([classes[i] == classes[j] for i, j in pairs])
        analyzers = {}
        for label, references in panels.items():
            texts = [as_newick(ref, topology_only=True) for ref in references]
            (batch_dir / f'{label}_references.nwk').write_text('\n'.join(texts) + '\n')
            analyzer = TreeAnalysis(''.join(texts))
            if analyzer.references.ndistinct != N_REFERENCES:
                raise RuntimeError('a reference panel unexpectedly lost distinct trees')
            analyzers[label] = analyzer
        (batch_dir / 'generating_species_trees.nwk').write_text('\n'.join(as_newick(tree) for tree in true) + '\n')
        (batch_dir / 'complete_gene_trees.nwk').write_text('\n'.join(as_newick(tree) for tree in genes) + '\n')
        write_tsv(batch_dir / 'gene_history.tsv', ('gene', 'generating_history'), (
            {'gene': i, 'generating_history': int(c)} for i, c in enumerate(classes, 1)))
        mixed_splits = [unrooted_edge_masks(tree) for tree in panels['mixed']]
        complete = [SPECIES for _ in genes]
        full, all_valid = spectral_distances(genes, complete, analyzers)
        if not all(all_valid):
            raise RuntimeError('a complete gene tree produced an invalid topology score')
        full[COMMON_RF] = full[MIXED_RF]
        full[DIRECT] = np.array([normalized_rf(split_masks[i], split_masks[j], FULL_MASK) for i, j in pairs])
        rows.extend(compare_pairs({'number': batch_id, 'genes': genes}, 'complete', 0, complete,
                                  split_masks, analyzers, mixed_splits, full, pairs, same))
        mask_rows = []
        for mode, offset in (('independent', 2), ('common', 3)):
            rng = random.Random(seed + offset)
            for n_taxa in MASK_SIZES[1:]:
                for repeat in range(1, args.mask_replicates + 1):
                    if mode == 'independent':
                        retained = [sorted(rng.sample(SPECIES, n_taxa)) for _ in genes]
                    else:
                        retained = [sorted(rng.sample(SPECIES, n_taxa))] * len(genes)
                    mask_rows.extend({'mode': mode, 'replicate': repeat, 'species_per_gene': n_taxa,
                                      'gene': i, 'retained_taxa': ','.join(labels)}
                                     for i, labels in enumerate(retained, 1))
                    rows.extend(compare_pairs({'number': batch_id, 'genes': genes}, mode, repeat, retained,
                                              split_masks, analyzers, mixed_splits, full, pairs, same))
        write_tsv(batch_dir / 'masks.tsv', ('mode', 'replicate', 'species_per_gene', 'gene', 'retained_taxa'),
                  mask_rows)
        print(f'Completed batch {batch_id} of {args.batches}', flush=True)
    write_tsv(output / 'replicates.tsv', OUTPUT_COLUMNS, rows)
    summary = summarize(rows)
    write_tsv(output / 'summary.tsv', tuple(summary[0]), summary)
    figure(summary, output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('results'))
    parser.add_argument('--seed', type=int, default=61251)
    parser.add_argument('--batches', type=int, default=3)
    parser.add_argument('--genes-per-history', type=int, default=18)
    parser.add_argument('--mask-replicates', type=int, default=12)
    parser.add_argument('--branch-scale', type=float, default=0.8)
    parser.add_argument('--treesignal-commit', help='source commit to record for this installation')
    args = parser.parse_args()
    if min(args.batches, args.genes_per_history, args.mask_replicates) < 1:
        parser.error('batches, genes per history and mask replicates must be positive')
    if args.genes_per_history < 2:
        parser.error('at least two genes per history are required for discrimination')
    if not math.isfinite(args.branch_scale) or args.branch_scale <= 0:
        parser.error('branch scale must be finite and positive')
    run(args)


if __name__ == '__main__':
    main()
