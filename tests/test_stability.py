"""Mandatory: stability and determinism stress tests for all metaMalevich resolvers."""

from __future__ import annotations

import json
import math
from pathlib import Path

import pytest

from metamalevich.genus_plurality import genus_plurality
from metamalevich.resolve import resolve
from metamalevich.taxonomy import Taxonomy, parse_taxdump

pytestmark = pytest.mark.mandatory

ALL_RESOLVERS = ("hard", "probability_sum", "genus_plurality", "gated_neighbour", "path_consensus")


def _mini_taxonomy(tmp_path: Path) -> Taxonomy:
    root = tmp_path / "taxdump"
    root.mkdir(parents=True, exist_ok=True)
    (root / "nodes.dmp").write_text(
        "\n".join(
            [
                "1\t|\t1\t|\tno rank\t|",
                "2\t|\t1\t|\tsuperkingdom\t|",
                "543\t|\t2\t|\tfamily\t|",
                "561\t|\t543\t|\tgenus\t|",
                "562\t|\t561\t|\tspecies\t|",
                "564\t|\t561\t|\tspecies\t|",
                "570\t|\t543\t|\tgenus\t|",
                "573\t|\t570\t|\tspecies\t|",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    (root / "names.dmp").write_text(
        "\n".join(
            [
                "1\t|\troot\t|\t\t|\tscientific name\t|",
                "2\t|\tBacteria\t|\t\t|\tscientific name\t|",
                "543\t|\tEnterobacteriaceae\t|\t\t|\tscientific name\t|",
                "561\t|\tEscherichia\t|\t\t|\tscientific name\t|",
                "562\t|\tEscherichia coli\t|\t\t|\tscientific name\t|",
                "564\t|\tEscherichia fergusonii\t|\t\t|\tscientific name\t|",
                "570\t|\tKlebsiella\t|\t\t|\tscientific name\t|",
                "573\t|\tKlebsiella pneumoniae\t|\t\t|\tscientific name\t|",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    return parse_taxdump(root)


def _run_resolver(
    method: str,
    distributions: dict[str, dict[int, float]],
    edges: list[dict],
    taxonomy: Taxonomy,
    lengths: dict[str, int] | None = None,
) -> dict[str, dict[int, float]]:
    if method == "genus_plurality":
        return genus_plurality(distributions, edges, taxonomy, lengths=lengths)
    return resolve(distributions, edges, method)


def _assert_valid_distributions(result: dict[str, dict[int, float]], expected_nodes: set[str]) -> None:
    assert set(result.keys()) == expected_nodes
    for uid, weights in result.items():
        if not weights:
            continue
        for tid, w in weights.items():
            assert isinstance(tid, int) and tid > 0
            assert math.isfinite(w) and w >= 0.0, f"bad weight on {uid}: {tid}={w}"
        assert sum(weights.values()) == pytest.approx(1.0, abs=1e-6)


@pytest.mark.parametrize("method", ALL_RESOLVERS)
def test_resolvers_handle_empty_graph(tmp_path: Path, method: str) -> None:
    """Every resolver handles an empty graph cleanly without raising."""
    taxonomy = _mini_taxonomy(tmp_path)
    out = _run_resolver(method, {}, [], taxonomy, lengths={})
    assert out == {}


@pytest.mark.parametrize("method", ALL_RESOLVERS)
def test_resolvers_handle_isolated_and_uncoloured_components(tmp_path: Path, method: str) -> None:
    """Isolated single-node components (coloured and uncoloured) produce valid normalized outputs."""
    taxonomy = _mini_taxonomy(tmp_path)
    distributions = {
        "u1": {562: 0.7, 564: 0.3},
        "u2": {573: 1.0},
        "u3": {},
    }
    out = _run_resolver(method, distributions, [], taxonomy, lengths={"u1": 500, "u2": 300, "u3": 100})
    _assert_valid_distributions(out, {"u1", "u2", "u3"})
    assert out["u3"] == {}
    assert out["u2"] == {573: pytest.approx(1.0, abs=1e-9)}


@pytest.mark.parametrize("method", ALL_RESOLVERS)
def test_resolvers_handle_self_loops_and_parallel_edges(tmp_path: Path, method: str) -> None:
    """Self-loops and duplicate parallel edges never cause NaN, divergence, or crashes."""
    taxonomy = _mini_taxonomy(tmp_path)
    distributions = {
        "u1": {562: 0.6, 573: 0.4},
        "u2": {562: 0.8, 564: 0.2},
        "u3": {},
    }
    edges = [
        {"source": "u1", "target": "u1", "weight": 2.0},
        {"source": "u1", "target": "u2", "weight": 1.0},
        {"source": "u1", "target": "u2", "weight": 3.0},
        {"source": "u2", "target": "u3", "weight": 1.0},
        {"source": "u3", "target": "u3", "weight": 1.0},
    ]
    out = _run_resolver(method, distributions, edges, taxonomy, lengths={"u1": 400, "u2": 600, "u3": 200})
    _assert_valid_distributions(out, {"u1", "u2", "u3"})


@pytest.mark.parametrize("method", ALL_RESOLVERS)
def test_resolvers_handle_unknown_taxids_outside_taxonomy(tmp_path: Path, method: str) -> None:
    """Taxids absent from NCBI taxdump are handled gracefully without KeyError or NaN."""
    taxonomy = _mini_taxonomy(tmp_path)
    distributions = {
        "u1": {9999991: 0.7, 562: 0.3},
        "u2": {9999991: 0.5, 9999992: 0.5},
        "u3": {573: 1.0},
    }
    edges = [
        {"source": "u1", "target": "u2", "weight": 1.0},
        {"source": "u2", "target": "u3", "weight": 1.0},
    ]
    out = _run_resolver(method, distributions, edges, taxonomy, lengths={"u1": 300, "u2": 300, "u3": 300})
    _assert_valid_distributions(out, {"u1", "u2", "u3"})
    assert out["u1"] and out["u2"] and out["u3"]


@pytest.mark.parametrize("method", ALL_RESOLVERS)
def test_resolvers_are_strictly_deterministic_and_order_invariant(tmp_path: Path, method: str) -> None:
    """Repeated runs and reversed node/edge input orders produce identical serialized outputs."""
    taxonomy = _mini_taxonomy(tmp_path)
    distributions = {
        "u1": {562: 0.55, 564: 0.45},
        "u2": {562: 0.65, 573: 0.35},
        "u3": {573: 0.8, 562: 0.2},
        "u4": {},
        "u5": {564: 0.6, 562: 0.4},
    }
    edges = [
        {"source": "u1", "target": "u2", "weight": 1.5},
        {"source": "u2", "target": "u3", "weight": 1.0},
        {"source": "u2", "target": "u4", "weight": 0.5},
        {"source": "u1", "target": "u5", "weight": 2.0},
        {"source": "u5", "target": "u5", "weight": 1.0},
    ]
    lengths = {"u1": 800, "u2": 500, "u3": 400, "u4": 150, "u5": 600}

    def _canonical(res: dict[str, dict[int, float]]) -> str:
        return json.dumps(
            {uid: {str(k): round(v, 12) for k, v in sorted(w.items())} for uid, w in sorted(res.items())},
            sort_keys=True,
        )

    baseline = _canonical(_run_resolver(method, distributions, edges, taxonomy, lengths=lengths))
    for _ in range(5):
        again = _canonical(_run_resolver(method, distributions, edges, taxonomy, lengths=lengths))
        assert again == baseline

    rev_distributions = dict(reversed(list(distributions.items())))
    rev_edges = list(reversed(edges))
    rev_lengths = dict(reversed(list(lengths.items())))
    reordered = _canonical(_run_resolver(method, rev_distributions, rev_edges, taxonomy, lengths=rev_lengths))
    assert reordered == baseline
