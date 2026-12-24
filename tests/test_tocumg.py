"""Mandatory: ToCUMG colour layers and weights are read from MetaMetro, not recoloured here."""

from __future__ import annotations

from pathlib import Path

import pytest

from metamalevich.solve import _colour_distributions
from metamalevich.tocumg import (
    edge_colour_distributions,
    load_selected,
    node_colour_distributions,
)

pytestmark = pytest.mark.mandatory


def test_load_selected_keeps_one_namespace(tmp_path: Path) -> None:
    """composition_kmeans is a MetaMetro colouring, not a metamalevich palette."""
    from metametro.bench.build import build

    result = build("bubble_strain_2", outdir=tmp_path / "bench")
    graph = load_selected(result.outdir, ["composition_kmeans"])
    assert {row["namespace"] for row in graph.colors or []} == {"composition"}
    assert graph.unitigs
    # MetaMetro 0.35.0 (#1359) preserves numeric CFA annotations on CDBG without breaking loads.
    assert any(layer.namespace == "cfa" for layer in (graph.annotations or []))


def test_weighted_kraken2_node_and_edge_distributions(tmp_path: Path) -> None:
    """colour_from_kraken2_file_weighted -> cfa_to_cdbg weights are preserved accurately."""
    from metametro.bench.build import build
    from metametro.contracts.classifiers import colour_from_kraken2_file_weighted
    from metametro.converters.cfa_to_cdbg import cfa_to_cdbg
    from metametro.formats.cfa.io import load_cfa

    result = build("bubble_strain_2", outdir=tmp_path / "bench")
    cfa = load_cfa(result.outdir / "cfa")
    assert len(cfa.nodes) >= 3 and cfa.edges

    # Pick an edge and its two endpoints plus a third unclassified node.
    edge0 = cfa.edges[0]
    n1 = edge0["source"]
    n2 = edge0["target"]
    others = [row["node_id"] for row in cfa.nodes if row["node_id"] not in {n1, n2}]
    n3 = others[0]
    lengths = {nid: len(seq) for nid, seq in cfa.sequences.items()}

    kraken = tmp_path / "weighted.kraken"
    kraken.write_text(
        "\n".join(
            [
                f"C\t{n1}\t562\t{lengths[n1]}\t562:80 573:20",
                f"C\t{n2}\t573\t{lengths[n2]}\t562:30 573:70",
                f"U\t{n3}\t0\t{lengths[n3]}\t0:10",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    painted = colour_from_kraken2_file_weighted(cfa, kraken, operation="replace")
    cdbg = cfa_to_cdbg(painted)
    assert cdbg.color_weights

    uid_for_cfa = {m.cfa_node_id: m.unitig_id for m in cdbg.mapping}
    assert uid_for_cfa[n1] != uid_for_cfa[n2]

    node_dist = node_colour_distributions(cdbg)
    assert node_dist == _colour_distributions(cdbg)

    n1_dist = node_dist[uid_for_cfa[n1]]
    n2_dist = node_dist[uid_for_cfa[n2]]
    n3_dist = node_dist[uid_for_cfa[n3]]

    assert n1_dist[562] == pytest.approx(0.8, abs=1e-6)
    assert n1_dist[573] == pytest.approx(0.2, abs=1e-6)
    assert n2_dist[562] == pytest.approx(0.3, abs=1e-6)
    assert n2_dist[573] == pytest.approx(0.7, abs=1e-6)
    assert n3_dist == {}

    edge_dist = edge_colour_distributions(cdbg)
    # edge0 connects n1 (0.8/0.2) and n2 (0.3/0.7): min shares are 0.3 and 0.2 -> normalized 0.6 and 0.4.
    assert edge_dist[edge0["edge_id"]][562] == pytest.approx(0.6, abs=1e-6)
    assert edge_dist[edge0["edge_id"]][573] == pytest.approx(0.4, abs=1e-6)

    # Without color_weights, node_colour_distributions falls back to uniform mass across taxa.
    cdbg.color_weights = None
    unweighted = node_colour_distributions(cdbg)
    assert unweighted[uid_for_cfa[n1]][562] == pytest.approx(0.5, abs=1e-6)
    assert unweighted[uid_for_cfa[n1]][573] == pytest.approx(0.5, abs=1e-6)
