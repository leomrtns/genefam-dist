# Copyright (C) 2026 Leonardo de Oliveira Martins
# SPDX-License-Identifier: MIT

import gc
import sys
import weakref

import pytest

from treesignal import (
    Context,
    TreeAnalysis,
    TreeSpace,
    analyze_files,
    from_tree_spaces,
    from_tree_spaces_lengths,
    generate_references,
)


TREE = "((A:1,B:1):1,(C:1,(D:1,E:1):1):1);"
SHORT_TREE = "((A,B),(C,D));"


def logging_context(level="info"):
    events = []
    return Context(level=level, logger=lambda severity, message: events.append((severity, message))), events


def test_native_comparison_uses_reference_context_unless_overridden():
    gene_context, gene_events = logging_context()
    ref_context, ref_events = logging_context()
    override, override_events = logging_context()
    gene = TreeSpace(TREE, context=gene_context)
    references = TreeSpace(TREE, rooted=True, context=ref_context)

    assert gene.context is gene_context
    assert references.context is ref_context
    assert from_tree_spaces(gene, references) == (0.0,) * 6
    assert not gene_events
    assert ref_events and all(level == "info" for level, _ in ref_events)

    ref_events.clear()
    assert from_tree_spaces(gene, references, context=override) == (0.0,) * 6
    assert not gene_events and not ref_events
    assert override_events and all(level == "info" for level, _ in override_events)


def test_warning_threshold_is_per_context(capfd):
    warnings, warning_events = logging_context("warning")
    errors, error_events = logging_context("error")
    gene = TreeSpace(SHORT_TREE)
    references = TreeSpace(SHORT_TREE, rooted=True)

    assert from_tree_spaces(gene, references, context=warnings) == (-1.0,) * 6
    assert warning_events and all(level == "warning" for level, _ in warning_events)
    assert from_tree_spaces(gene, references, context=errors) == (-1.0,) * 6
    assert not error_events
    assert capfd.readouterr().err == ""


def test_analyze_files_uses_explicit_and_retained_contexts(tmp_path):
    ref_context, ref_events = logging_context()
    override, override_events = logging_context()
    references = TreeSpace(TREE, rooted=True, context=ref_context)
    analysis = TreeAnalysis(references)
    gene = tmp_path / "family.nwk"
    gene.write_text(TREE, encoding="utf-8")

    assert analysis.compare(TREE)["patristic"] == (0.0,)
    assert len(ref_events) >= 2  # both patristic matrices use the chosen context
    ref_events.clear()
    rows = analyze_files(gene, analysis, metrics="patristic", context=override)
    assert rows == [{"family": "family.nwk", "reference": 1, "metric": "patristic", "value": 0.0}]
    assert override_events and not ref_events


def test_context_writes_to_file_and_callback(tmp_path):
    path = tmp_path / "diagnostics.log"
    events = []
    context = Context(level="info", log_file=str(path),
                      logger=lambda level, message: events.append((level, message)))
    TreeSpace(TREE).patristic_matrix(context=context)
    del context

    assert events and all(level == "info" for level, _ in events)
    assert any(message in path.read_text(encoding="utf-8") for _, message in events)


def test_logger_failures_preserve_the_original_result_or_exception(monkeypatch):
    failures = []
    monkeypatch.setattr(sys, "unraisablehook", failures.append)

    def fail(level, message):
        raise RuntimeError(f"logger failed: {level}")

    context = Context(level="info", logger=fail)
    assert TreeSpace(TREE).patristic_matrix(context=context) == TreeSpace(TREE).patristic_matrix()
    assert any(str(error.exc_value) == "logger failed: info" for error in failures)

    with pytest.raises(ValueError):
        TreeSpace("not a tree", context=context)
    assert any(str(error.exc_value) == "logger failed: error" for error in failures)


def test_copy_mapping_cannot_reinitialize_a_tree_during_comparison():
    events = []
    gene = TreeSpace(TREE, context=Context(logger=lambda level, message: events.append((level, message))))
    references = TreeSpace(TREE)

    def mapping():
        gene.__init__("((A:1,B:1):1,(C:1,(D:1,(E:1,F:1):1):1):1);", context=None)
        yield from range(5)

    with pytest.raises(ValueError, match="changed while reading copy_mapping"):
        from_tree_spaces_lengths(gene, references, copy_mapping=mapping())
    assert gene.context is None
    assert events and events[-1][0] == "error"


def test_interleaving_seeded_generation_keeps_results_reproducible():
    first, first_events = logging_context()
    second, second_events = logging_context()
    species = tuple("ABCDEFGH")
    initial = generate_references(species, count=7, seed=42, context=first)
    assert first_events and not second_events
    first_events.clear()
    other = generate_references(species, count=7, seed=73, context=second)
    assert second_events and not first_events
    repeated = generate_references(species, count=7, seed=42, context=first)

    assert initial.context is first and other.context is second
    assert initial.newick == repeated.newick
    assert initial.newick != other.newick


def test_legacy_wrappers_forward_context():
    pytest.importorskip("dendropy")
    from treesignal import TreeSignal, lowlevel_calculate_spectrum_from_tree_strings

    context, events = logging_context()
    scores = lowlevel_calculate_spectrum_from_tree_strings(TREE, TREE, context=context)
    assert scores.tolist() == [0.0] * 6
    assert events

    events.clear()
    analysis = TreeSignal(context=context)
    analysis.update_sptrees_from_string(TREE)
    assert analysis(TREE, string=True).tolist() == [0.0] * 6
    assert events


def test_tree_space_subclass_retains_context():
    class DerivedTreeSpace(TreeSpace):
        pass

    context, events = logging_context()
    tree = DerivedTreeSpace(TREE, context=context)
    assert tree.context is context
    assert tree.patristic_matrix() == TreeSpace(TREE).patristic_matrix()
    assert events and all(level == "info" for level, _ in events)


def test_context_logger_tree_cycle_is_collectable():
    class Marker:
        pass

    def create_cycle():
        marker = Marker()

        def logger(level, message):
            return tree, marker

        tree = TreeSpace(TREE, context=Context(logger=logger))
        return weakref.ref(marker)

    marker = create_cycle()
    gc.collect()
    assert marker() is None


def test_context_is_usable_in_a_subinterpreter():
    interpreters = pytest.importorskip("_xxsubinterpreters")
    main_context, events = logging_context()
    interpreter = interpreters.create()
    try:
        interpreters.run_string(interpreter, f"""
from treesignal import Context, TreeSpace
events = []
context = Context(level="info", logger=lambda level, message: events.append((level, message)))
tree = TreeSpace({TREE!r}, context=context)
assert len(tree.patristic_matrix()) == 5
assert events and events[-1][0] == "info"
""")
    finally:
        interpreters.destroy(interpreter)

    assert not events
    assert len(TreeSpace(TREE, context=main_context).patristic_matrix()) == 5
    assert events and events[-1][0] == "info"
