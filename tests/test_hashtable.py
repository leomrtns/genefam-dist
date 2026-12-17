# Copyright (C) 2026 Leonardo de Oliveira Martins
# SPDX-License-Identifier: MIT

import pytest

from treesignal import TreeSpace, from_tree_spaces_lengths


def test_native_label_index_matches_large_trees_in_different_orders():
    def balanced_tree(labels):
        if len(labels) == 1:
            return f"{labels[0]}:1"
        middle = len(labels) // 2
        return f"({balanced_tree(labels[:middle])},{balanced_tree(labels[middle:])}):1"

    labels = [f"species{index:03}" for index in range(128)]
    gene = TreeSpace(balanced_tree(labels) + ";")
    references = TreeSpace(balanced_tree(labels[::-1]) + ";", rooted=True)

    assert from_tree_spaces_lengths(gene, references) == pytest.approx((0, 0, 0))
