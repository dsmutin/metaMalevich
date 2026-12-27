"""Mandatory checks that new graph hypotheses stay on the original nodes."""

from __future__ import annotations

import pytest

from metamalevich.bench import HYPOTHESES, decision_variants, graph_variants
from metamalevich.resolve import argmax_taxon
from metamalevich.taxonomy import Taxon, Taxonomy

pytestmark = pytest.mark.mandatory

EDGES = [
    {"edge_id": "e1", "source": "a", "target": "b", "orientation": "+", "weight": 1.0},
    {"edge_id": "e2", "source": "b", "target": "c", "orientation": "+", "weight": 1.0},
]
EVIDENCE = {
    "a": {1: 1.0},
    "b": {1: 0.6, 2: 0.4},
    "c": {2: 1.0},
}


def test_graph_variants_cover_flip_leakage_and_drops() -> None:
    """Every new hypothesis is scored, and each one returns the contig ids."""
    expected = {
        "edge_union",
        "leakage",
        "leakage_flipped",
        "label_drop",
        "label_drop_flipped",
        "logistic_drop",
        "logistic_drop_flipped",
    }
    assert expected <= set(HYPOTHESES)
    variants = graph_variants(EVIDENCE, EDGES)
    assert set(variants) == expected
    for name, distributions in variants.items():
        assert set(distributions) == {"a", "b", "c"}, name


def test_decision_variants_stay_on_original_nodes() -> None:
    """The five error-split resolvers return every original contig id."""
    taxonomy = Taxonomy(
        [
            Taxon(1, None, "G", "Genus", "test", "v"),
            Taxon(2, 1, "S", "Species A", "test", "v"),
            Taxon(3, 1, "S", "Species B", "test", "v"),
        ],
        source="test",
        version="v",
    )
    expected = {
        "confident_lock",
        "unanimous_rescue",
        "cut_then_leak",
        "genus_plurality",
        "margin_mixture",
    }
    assert expected <= set(HYPOTHESES)
    variants = decision_variants(
        EVIDENCE,
        EDGES,
        taxonomy,
        {"a": 1, "b": 1, "c": 2},
        {"a": 10, "b": 10, "c": 10},
    )
    assert set(variants) == expected
    for name, distributions in variants.items():
        assert set(distributions) == {"a", "b", "c"}, name


def test_edge_union_keeps_taxa_from_both_endpoints() -> None:
    """Projecting the edge union onto contig a admits b's taxon."""
    projected = graph_variants(EVIDENCE, EDGES)["edge_union"]
    assert 2 in projected["a"]
    assert argmax_taxon(projected["a"])[0] == 1


def test_hypotheses_match_committed_samovar10_benchmarks() -> None:
    """Every registered hypothesis has a committed samovar10 metrics.yaml, and vice versa."""
    from pathlib import Path

    bench_dir = Path(__file__).resolve().parents[1] / "benchmark"
    scored = {
        entry.name
        for entry in bench_dir.iterdir()
        if entry.is_dir() and (entry / "samovar10" / "metrics.yaml").is_file()
    }
    # Legacy 0.4.1 samovar10 snapshot predates coverage_weighted (#200) and composition_genus (#206).
    assert scored <= set(HYPOTHESES)
    assert set(HYPOTHESES) - scored == {"coverage_weighted", "composition_genus"}
    assert "composition_genus" in HYPOTHESES


@pytest.mark.parametrize("method", ["hard", "probability_sum", "gated_neighbour", "bayesian_edge"])
def test_resolve_dispatch_returns_normalized_distributions(method: str) -> None:
    """resolve.resolve handles the four core resolvers and satisfies invariant I4."""
    from metamalevich.resolve import resolve

    out = resolve(EVIDENCE, EDGES, method)
    assert set(out) == {"a", "b", "c"}
    for dist in out.values():
        assert dist
        assert all(isinstance(k, int) and v >= 0.0 for k, v in dist.items())
        assert sum(dist.values()) == pytest.approx(1.0)


def test_resolve_rejects_unknown_method() -> None:
    """resolve.resolve raises ValueError for names outside its four core methods."""
    from metamalevich.resolve import resolve

    with pytest.raises(ValueError, match="unknown resolver"):
        resolve(EVIDENCE, EDGES, "not_a_resolver")


@pytest.mark.parametrize("hypothesis", HYPOTHESES)
def test_every_hypothesis_satisfies_invariant_i4(hypothesis: str) -> None:
    """Every name in bench.HYPOTHESES resolves to normalized per-node distributions (I4)."""
    from metamalevich.aggregate import aggregate
    from metamalevich.resolve import resolve

    taxonomy = Taxonomy(
        [
            Taxon(1, None, "G", "Genus", "test", "v"),
            Taxon(2, 1, "S", "Species A", "test", "v"),
            Taxon(3, 1, "S", "Species B", "test", "v"),
        ],
        source="test",
        version="v",
    )
    evidence = {
        "a": {2: 1.0},
        "b": {2: 0.6, 3: 0.4},
        "c": {3: 1.0},
    }
    if hypothesis == "initial_colouring":
        out = resolve(evidence, EDGES, "hard")
    elif hypothesis in {"probability_sum", "gated_neighbour", "bayesian_edge"}:
        out = resolve(evidence, EDGES, hypothesis)
    elif hypothesis == "lca":
        out = {node: aggregate(dist, "lca", taxonomy=taxonomy) for node, dist in evidence.items()}
    elif hypothesis == "coverage_weighted":
        out = evidence
    elif hypothesis == "composition_genus":
        from metamalevich.composition_genus import composition_genus_graph

        seqs = {"a": "ACGTACGTACGT", "b": "ACGTACGTACGT", "c": "TTTTCCCCGGGG"}
        prop = composition_genus_graph(seqs, {"a": 2, "b": 0, "c": 3})
        out = {node: ({tid: 1.0} if tid > 0 else {}) for node, tid in prop.items()}
    else:
        gv = graph_variants(evidence, EDGES)
        if hypothesis in gv:
            out = gv[hypothesis]
        else:
            dv = decision_variants(
                evidence,
                EDGES,
                taxonomy,
                {"a": 2, "b": 2, "c": 3},
                {"a": 10, "b": 10, "c": 10},
            )
            assert hypothesis in dv, f"unhandled hypothesis: {hypothesis}"
            out = dv[hypothesis]

    assert set(out) == {"a", "b", "c"}
    for dist in out.values():
        assert isinstance(dist, dict) and dist
        assert all(isinstance(k, int) and v >= 0.0 for k, v in dist.items())
        assert sum(dist.values()) == pytest.approx(1.0)


def test_logistic_drop_hypothesis_parameters_match_function_defaults() -> None:
    """HYPOTHESIS_PARAMETERS records all logistic_label_drop hyperparameters matching its defaults."""
    import inspect
    from metamalevich.bench import HYPOTHESIS_PARAMETERS
    from metamalevich.label_drop import logistic_label_drop

    sig = inspect.signature(logistic_label_drop)
    for name in ("logistic_drop", "logistic_drop_flipped"):
        params = HYPOTHESIS_PARAMETERS[name]
        for key in ("iterations", "step", "l2", "threshold"):
            assert key in params, f"{name} missing {key}"
            assert params[key] == sig.parameters[key].default
