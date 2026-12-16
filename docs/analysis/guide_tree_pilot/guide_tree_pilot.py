"""Profile .nw archive members and compare held-out families to two topology panels."""

import argparse
from collections import Counter
import csv
import json
from pathlib import Path
import random
import re
import tarfile

import dendropy
import matplotlib.pyplot as plt
import numpy as np
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from treesignal import TreeAnalysis, TreeSpace


def read_trees(archive):
    with tarfile.open(archive) as data:
        for member in data:
            if not member.isfile() or not member.name.endswith(".nw"):
                continue
            with data.extractfile(member) as source:
                tree = dendropy.Tree.get(
                    data=source.read().decode("utf-8"),
                    schema="newick",
                    preserve_underscores=True,
                )
            yield Path(member.name).stem, tree


def write_table(path, columns, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(columns)
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    seed = 2026
    rng = random.Random(seed)
    trees = sorted(read_trees(args.archive), key=lambda item: item[0])
    species_counts = {}
    coverage = Counter()
    profiles = []
    for family, tree in trees:
        labels = [node.taxon.label for node in tree.leaf_node_iter()]
        if len(set(labels)) != len(labels) or any(len(label) < 5 for label in labels):
            raise ValueError(f"{family}: short or non-unique OMA leaf labels")
        counts = Counter(label[:5] for label in labels)
        species_counts[family] = counts
        coverage.update(code for code, count in counts.items() if count == 1)
        edge_count = sum(node.edge_length is not None for node in tree.preorder_node_iter()
                         if node is not tree.seed_node)
        profiles.append((family, len(labels), len(counts), max(counts.values()), edge_count,
                         sum(re.fullmatch(r"[A-Z0-9]{5}\d+", label) is None for label in labels)))
    write_table(args.output / "family-profile.tsv",
                ("family", "leaves", "species", "max_copies_per_species", "length_edges",
                 "labels_outside_oma_pattern"), profiles)

    species = sorted(sorted(coverage, key=lambda code: (-coverage[code], code))[:12])
    eligible = []
    for family, tree in trees:
        if all(species_counts[family][code] == 1 for code in species):
            tree.retain_taxa_with_labels([
                node.taxon.label for node in tree.leaf_node_iter()
                if node.taxon.label[:5] in species
            ])
            for node in tree.leaf_node_iter():
                node.taxon.label = node.taxon.label[:5]
            eligible.append((family, tree.as_string(schema="newick", suppress_rooting=True,
                                                   suppress_edge_lengths=True).strip()))

    rng.shuffle(eligible)
    references, held_out = eligible[:12], eligible[12:]
    if len(held_out) < 3:
        raise ValueError(f"Only {len(eligible)} eligible families on the fixed species panel")

    shuffled = []
    for _, tree in references:
        labels = species.copy()
        rng.shuffle(labels)
        mapping = dict(zip(species, labels))
        shuffled.append(re.sub(r"[A-Z0-9]{5}", lambda match: mapping[match[0]], tree))
    metrics = ("duplication", "loss", "deep_coalescence", "rf", "hdist", "spr")
    summary = {}
    score_rows = []
    pca_rows = []
    ref_rows = []
    family_mean_rf = {}
    figure, axes = plt.subplots(1, 3, figsize=(12, 3.9), layout="constrained")
    for panel, newicks in (("empirical", [tree for _, tree in references]),
                           ("label_permuted", shuffled)):
        space = TreeSpace("".join(newicks), rooted=True)
        if space.ndistinct != len(newicks):
            raise ValueError(f"{panel}: input references contain duplicate rooted topologies")
        ref_rows.extend((panel, i, family, newick) for i, ((family, _), newick)
                        in enumerate(zip(references, newicks), 1))
        analysis = TreeAnalysis(space)
        for i, newick in enumerate(newicks):
            if analysis.compare(newick, metrics="topology")["topology"][i * len(metrics) + 3] != 0:
                raise ValueError(f"{panel}: unexpected reference order at index {i + 1}")
        values = np.asarray([analysis.compare(tree, metrics="topology")["topology"]
                             for _, tree in held_out])
        if not np.isfinite(values).all() or (values < 0).any():
            raise ValueError(f"{panel}: invalid native spectrum value")
        varied = values.std(axis=0) > 0
        pca = PCA(n_components=2)
        coordinates = pca.fit_transform(StandardScaler().fit_transform(values[:, varied]))
        pca_rows.extend((panel, family, *coordinates[i])
                        for i, (family, _) in enumerate(held_out))
        spectra = values.reshape(len(held_out), len(newicks), len(metrics))
        family_mean_rf[panel] = spectra[:, :, 3].mean(axis=1)
        axis = axes[len(family_mean_rf) - 1]
        axis.scatter(*coordinates.T, s=10, alpha=0.42, linewidths=0, color="#056574")
        axis.set_title("Empirical references" if panel == "empirical" else "Label-permuted references")
        axis.set_xlabel(f"PC1 ({pca.explained_variance_ratio_[0]:.1%})")
        axis.set_ylabel(f"PC2 ({pca.explained_variance_ratio_[1]:.1%})")
        score_rows.extend((panel, family, j + 1, metric, spectra[i, j, k])
                          for i, (family, _) in enumerate(held_out)
                          for j in range(len(newicks)) for k, metric in enumerate(metrics))
        summary[panel] = {
            "mean_raw_scores": dict(zip(metrics, spectra.mean(axis=(0, 1)).tolist())),
            "distinct_held_out_spectra": len(np.unique(values, axis=0)),
            "varied_columns": int(varied.sum()),
            "first_two_pc_variance_fractions": pca.explained_variance_ratio_.tolist(),
        }

    rf_difference = family_mean_rf["label_permuted"] - family_mean_rf["empirical"]
    axes[2].hist(rf_difference, bins=20, color="#056574")
    axes[2].axvline(0, color="#555555", linestyle="--", linewidth=1)
    axes[2].set_title("Held-out families")
    axes[2].set_xlabel("Mean RF, permuted minus empirical")
    axes[2].set_ylabel("Families")
    figure.savefig(args.output / "guide-tree-pilot.png", dpi=180)
    plt.close(figure)

    write_table(args.output / "references.tsv", ("panel", "reference", "source_family", "newick"), ref_rows)
    write_table(args.output / "spectra.tsv", ("panel", "family", "reference", "metric", "value"), score_rows)
    write_table(args.output / "pca.tsv", ("panel", "family", "pc1", "pc2"), pca_rows)
    report = {
        "archive": args.archive.name,
        "seed": seed,
        "guide_trees": len(trees),
        "species_codes": len(set().union(*(set(counts) for counts in species_counts.values()))),
        "trees_with_any_nonstem_edge_lengths": sum(row[4] > 0 for row in profiles),
        "trees_with_multiple_copies_per_species_code": sum(row[3] > 1 for row in profiles),
        "labels_outside_oma_pattern": sum(row[5] for row in profiles),
        "fixed_panel_species": species,
        "reference_families": len(references),
        "held_out_families": len(held_out),
        "held_out_closer_to_empirical_by_mean_rf": int((rf_difference > 0).sum()),
        "panels": summary,
    }
    report_text = json.dumps(report, indent=2) + "\n"
    (args.output / "summary.json").write_text(report_text, encoding="utf-8")
    print(report_text, end="")


if __name__ == "__main__":
    main()
