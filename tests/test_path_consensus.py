"""path_consensus reads length-2 paths in the local subgraph."""

from __future__ import annotations

import pytest

from metamalevich.resolve import argmax_taxon, resolve

pytestmark = pytest.mark.mandatory

EDGES = [
    {"edge_id": "e1", "source": "n1", "target": "n2", "weight": 1.0},
    {"edge_id": "e2", "source": "n2", "target": "n3", "weight": 1.0},
]


def test_path_consensus_relabels_the_middle_of_an_agreeing_path() -> None:
    """The two ends call taxon 10, so the uncertain middle node takes taxon 10."""
    distributions = {
        "n1": {10: 1.0},
        "n2": {20: 0.6, 10: 0.4},
        "n3": {10: 1.0},
    }
    resolved = resolve(distributions, EDGES, "path_consensus")
    assert argmax_taxon(resolved["n2"])[0] == 10
    assert argmax_taxon(resolved["n1"])[0] == 10
    assert argmax_taxon(resolved["n3"])[0] == 10


def test_path_consensus_leaves_a_node_when_path_ends_disagree() -> None:
    """Disagreeing path ends do not rewrite the middle node."""
    distributions = {
        "n1": {10: 1.0},
        "n2": {20: 0.6, 10: 0.4},
        "n3": {30: 1.0},
    }
    resolved = resolve(distributions, EDGES, "path_consensus")
    assert resolved["n2"] == distributions["n2"]
