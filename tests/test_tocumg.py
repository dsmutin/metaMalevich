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


def _make_multimember_cdbg(*, with_mapping: bool = True, collide_cfa_with_unitig_id: bool = False):
    """Build a Cdbg with two multi-member unitigs and weighted kraken2 + non-kraken2 colours."""
    from metametro.formats.cdbg.model import Cdbg, Link, NodeMap, Unitig

    m2_id = "u000002" if collide_cfa_with_unitig_id else "n000002"
    unitigs = [
        Unitig(unitig_id="u000001", sequence="A" * 50, color_ids=[1, 2, 3, 99], members=["n000001", m2_id]),
        Unitig(unitig_id="u000002", sequence="C" * 20, color_ids=[1, 2], members=["n000003"]),
    ]
    mapping = (
        [
            NodeMap(cfa_node_id="n000001", unitig_id="u000001", ordinal=0, length=40, color_ids=[1, 2, 3]),
            NodeMap(cfa_node_id=m2_id, unitig_id="u000001", ordinal=1, length=10, color_ids=[1, 2]),
            NodeMap(cfa_node_id="n000003", unitig_id="u000002", ordinal=0, length=20, color_ids=[1, 2]),
        ]
        if with_mapping
        else []
    )
    links = [
        Link(link_id="e000001", source="u000001", target="u000002", orientation="++", color_ids=[1, 2]),
        Link(link_id="e000002", source="u000002", target="u000001", orientation="++", color_ids=[1, 2]),
    ]
    colors = [
        {"color_id": "1", "namespace": "kraken2", "value": "562"},
        {"color_id": "2", "namespace": "kraken2", "value": "573"},
        {"color_id": "3", "namespace": "kraken2", "value": "564"},
        {"color_id": "99", "namespace": "composition", "value": "cluster_0"},
    ]
    color_weights = [
        # u000001 member n000001 (len 40): 562=0.9, 573=0.1; taxon 564 has 0 weight -> must be omitted.
        {"target_type": "node", "target_id": "n000001", "color_id": "1", "weight": "0.9"},
        {"target_type": "node", "target_id": "n000001", "color_id": "2", "weight": "0.1"},
        {"target_type": "node", "target_id": "n000001", "color_id": "3", "weight": "0.0"},
        # u000001 member m2_id (len 10): 562=0.2, 573=0.8.
        {"target_type": "node", "target_id": m2_id, "color_id": "1", "weight": "0.2"},
        {"target_type": "node", "target_id": m2_id, "color_id": "2", "weight": "0.8"},
        # Invalid weights (negative, NaN, inf, non-numeric, non-kraken2 namespace) must be ignored.
        {"target_type": "node", "target_id": "n000001", "color_id": "3", "weight": "-5.0"},
        {"target_type": "node", "target_id": "n000001", "color_id": "3", "weight": "nan"},
        {"target_type": "node", "target_id": "n000001", "color_id": "3", "weight": "inf"},
        {"target_type": "node", "target_id": "n000001", "color_id": "3", "weight": "bad"},
        {"target_type": "node", "target_id": "n000001", "color_id": "99", "weight": "100.0"},
        # u000002 member n000003 (len 20): 562=0.25, 573=0.75.
        {"target_type": "node", "target_id": "n000003", "color_id": "1", "weight": "0.25"},
        {"target_type": "node", "target_id": "n000003", "color_id": "2", "weight": "0.75"},
        # Edge weights: e000001 weighted, e000002 only invalid weight -> uniform fallback.
        {"target_type": "edge", "target_id": "e000001", "color_id": "1", "weight": "0.8"},
        {"target_type": "edge", "target_id": "e000001", "color_id": "2", "weight": "0.2"},
        {"target_type": "edge", "target_id": "e000002", "color_id": "1", "weight": "-0.5"},
    ]
    return Cdbg(
        metadata={"schema_version": "1.0", "graph_id": "multi_member_test"},
        k=31,
        unitigs=unitigs,
        links=links,
        mapping=mapping,
        colors=colors,
        color_weights=color_weights,
    )


def test_multimember_unitig_length_scaling_summation_and_filtering() -> None:
    """Multi-member unitigs sum member weights scaled by mapping.length and drop zero/invalid weights."""
    graph = _make_multimember_cdbg(with_mapping=True, collide_cfa_with_unitig_id=False)
    dist = node_colour_distributions(graph)

    # u000001: 562 = 0.9*40 + 0.2*10 = 38.0; 573 = 0.1*40 + 0.8*10 = 12.0 -> 38/50=0.76, 12/50=0.24.
    assert dist["u000001"][562] == pytest.approx(0.76, abs=1e-9)
    assert dist["u000001"][573] == pytest.approx(0.24, abs=1e-9)
    # Zero/negative/NaN/inf-weighted taxon 564 must be omitted completely (never 0.0).
    assert 564 not in dist["u000001"]
    assert set(dist["u000001"].keys()) == {562, 573}

    assert dist["u000002"][562] == pytest.approx(0.25, abs=1e-9)
    assert dist["u000002"][573] == pytest.approx(0.75, abs=1e-9)

    # Edge distributions: e000001 weighted 0.8/0.2, e000002 falls back to uniform 0.5/0.5.
    edist = edge_colour_distributions(graph)
    assert edist["e000001"][562] == pytest.approx(0.8, abs=1e-9)
    assert edist["e000001"][573] == pytest.approx(0.2, abs=1e-9)
    assert edist["e000002"][562] == pytest.approx(0.5, abs=1e-9)
    assert edist["e000002"][573] == pytest.approx(0.5, abs=1e-9)


def test_multimember_fallback_to_unitig_members_when_mapping_empty() -> None:
    """When graph.mapping is empty, node_colour_distributions falls back to unitig.members with scale 1.0."""
    graph = _make_multimember_cdbg(with_mapping=False, collide_cfa_with_unitig_id=False)
    dist = node_colour_distributions(graph)

    # Unscaled sum across members: 562 = 0.9 + 0.2 = 1.1; 573 = 0.1 + 0.8 = 0.9 -> 0.55 / 0.45.
    assert dist["u000001"][562] == pytest.approx(0.55, abs=1e-9)
    assert dist["u000001"][573] == pytest.approx(0.45, abs=1e-9)
    assert 564 not in dist["u000001"]


def test_cfa_mapping_takes_priority_over_unitig_id_collision_and_direct_unitig_fallback() -> None:
    """A CFA node id matching another unitig_id routes via cfa_to_unitig; direct unitig_id still works as fallback."""
    graph = _make_multimember_cdbg(with_mapping=True, collide_cfa_with_unitig_id=True)
    dist = node_colour_distributions(graph)

    # Even though u000001's second member is named 'u000002', its weights belong to u000001, not u000002.
    assert dist["u000001"][562] == pytest.approx(0.76, abs=1e-9)
    assert dist["u000001"][573] == pytest.approx(0.24, abs=1e-9)
    assert dist["u000002"][562] == pytest.approx(0.25, abs=1e-9)
    assert dist["u000002"][573] == pytest.approx(0.75, abs=1e-9)

    # Direct unitig_id fallback still works when a target_id is not in cfa_to_unitig.
    from metametro.formats.cdbg.model import Cdbg, Unitig

    direct = Cdbg(
        metadata={"schema_version": "1.0", "graph_id": "direct_uid"},
        k=31,
        unitigs=[Unitig(unitig_id="u_direct", sequence="A" * 10, color_ids=[1, 2], members=["m_other"])],
        links=[],
        mapping=[],
        colors=[
            {"color_id": "1", "namespace": "kraken2", "value": "562"},
            {"color_id": "2", "namespace": "kraken2", "value": "573"},
        ],
        color_weights=[
            {"target_type": "node", "target_id": "u_direct", "color_id": "1", "weight": "0.9"},
            {"target_type": "node", "target_id": "u_direct", "color_id": "2", "weight": "0.1"},
        ],
    )
    direct_dist = node_colour_distributions(direct)
    assert direct_dist["u_direct"][562] == pytest.approx(0.9, abs=1e-9)
    assert direct_dist["u_direct"][573] == pytest.approx(0.1, abs=1e-9)
