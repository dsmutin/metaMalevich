"""Mandatory tests for trainable-model truth-leakage guard (#267)."""

from __future__ import annotations

import pytest

from metamalevich.leakage_guard import TruthLeakageError, require_no_truth_leakage

pytestmark = pytest.mark.mandatory


def test_leakage_guard_allows_clean_graph_features() -> None:
    """Annotator k-mer probabilities, 4-mer composition, length, and topology pass."""
    require_no_truth_leakage(
        feature_names=["kraken_p_10", "kraken_p_20", "kmer_4_aaaa", "contig_length", "coverage"],
        node_attributes={
            "c1": {"length": 1200, "kraken_argmax": 10, "coverage": 12.5},
            "c2": {"length": 800, "kraken_argmax": 20, "coverage": 9.0},
        },
        edges=[{"source": "c1", "target": "c2", "weight": 0.72, "orientation": "++"}],
    )


@pytest.mark.parametrize(
    "bad_feature",
    ["truth_taxon_id", "simulated_taxon_id", "ground_truth", "minimap_genus", "gold_label"],
)
def test_leakage_guard_rejects_truth_feature_names(bad_feature: str) -> None:
    """Forbidden truth or simulated taxon feature names raise TruthLeakageError."""
    with pytest.raises(TruthLeakageError, match="leakage"):
        require_no_truth_leakage(feature_names=["contig_length", bad_feature])


def test_leakage_guard_rejects_truth_in_node_or_edge_attributes() -> None:
    """Truth labels placed on graph nodes or edges raise TruthLeakageError."""
    with pytest.raises(TruthLeakageError, match=r"node\[c1\]\.simulated_taxon_id"):
        require_no_truth_leakage(
            node_attributes={"c1": {"length": 500, "simulated_taxon_id": 10}},
        )

    with pytest.raises(TruthLeakageError, match=r"edge\[0\]\.truth_taxon_id"):
        require_no_truth_leakage(
            edges=[{"source": "c1", "target": "c2", "weight": 0.8, "truth_taxon_id": 10}],
        )


def test_leakage_guard_rejects_simulated_truth_value_in_label_field() -> None:
    """Passing a simulated taxon id under a generic label/taxon_id key is caught when truth is supplied."""
    with pytest.raises(TruthLeakageError, match="simulated_truth"):
        require_no_truth_leakage(
            node_attributes={"c1": {"length": 500, "taxon_id": 10}},
            forbidden_values={"c1": 10},
        )


def test_rejects_camel_case_y_true_nested_and_str_int_forbidden_values() -> None:
    """CamelCase names, y_true/label_true, nested dicts, and str/int truth values are rejected."""
    for name in ("truthTaxonId", "goldLabel", "y_true", "label_true"):
        with pytest.raises(TruthLeakageError):
            require_no_truth_leakage(feature_names=["gc", name])

    with pytest.raises(TruthLeakageError, match="nested"):
        require_no_truth_leakage(node_attributes={"n1": {"nested": {"goldTaxon": 562}}})

    with pytest.raises(TruthLeakageError, match="simulated_truth"):
        require_no_truth_leakage(
            node_attributes={"n1": {"taxon_id": "562"}},
            forbidden_values={"n1": 562},
        )
