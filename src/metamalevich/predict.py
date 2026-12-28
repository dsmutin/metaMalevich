"""Prediction on existing MetaMetro classifier layers, without benchmark scoring."""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path

import metametro

from metamalevich import __version__
from metamalevich.aggregate import normalize
from metamalevich.reprofile import length_profile
from metamalevich.resolve import resolve
from metamalevich.tocumg import edge_colour_distributions, load_selected, node_colour_distributions

CLASSIFIERS = ("kraken2", "kaiju", "metax")
METHODS = ("probability_sum", "hard", "gated_neighbour", "path_consensus", "bayesian_edge", "hybrid", "hybrid_fill")


def _pool(layers: list[dict[str, dict[int, float]]]) -> dict[str, dict[int, float]]:
    """Each nonempty classifier casts one vote per element. Empty layers abstain."""
    result = {}
    for element in layers[0]:
        total = {}
        for layer in layers:
            for taxid, probability in layer[element].items():
                total[taxid] = total.get(taxid, 0.0) + probability
        result[element] = normalize(total)
    return result


def predict(bench: Path, colourings: Sequence[str], resolver: str = "gated_neighbour",
            *, similarities: Path | None = None, taxdump: Path | None = None) -> dict:
    """Return unitig distributions and fractions of assembled bases by predicted taxid."""
    if not colourings or any(name not in CLASSIFIERS for name in colourings):
        raise ValueError(f"select classifier layers from {CLASSIFIERS}")
    names = sorted(set(colourings))
    if len(names) != len(colourings):
        raise ValueError("duplicate classifier layer")
    if resolver not in METHODS:
        raise ValueError(f"unknown prediction method: {resolver}")
    if resolver in ("hybrid", "hybrid_fill"):
        if similarities is None or taxdump is None:
            raise ValueError(f"{resolver} requires --similarities and --taxdump")
    elif similarities is not None or taxdump is not None:
        raise ValueError("--similarities and --taxdump require hybrid or hybrid_fill")
    graph = load_selected(bench, names)
    lengths = {u.unitig_id: len(u.sequence) for u in graph.unitigs}
    if not lengths or not all(lengths.values()):
        raise ValueError("prediction requires nonempty unitig sequences")
    nodes = []
    links = []
    support = {}
    for name in names:
        node_layer = node_colour_distributions(graph, name)
        link_layer = edge_colour_distributions(graph, name)
        n_nodes = sum(map(bool, node_layer.values()))
        n_links = sum(map(bool, link_layer.values()))
        if not n_nodes and not (resolver == "bayesian_edge" and n_links):
            raise ValueError(f"{name} has no usable colours for {resolver}")
        support[name] = {"unitigs": n_nodes, "links": n_links}
        nodes.append(node_layer)
        if resolver == "bayesian_edge":
            links.append(link_layer)
    evidence = _pool(nodes)
    edges = [
        {"edge_id": link.link_id, "source": link.source, "target": link.target}
        for link in graph.links
    ]
    # An explicit empty edge distribution suppresses endpoint-derived colours.
    edge_dist = _pool(links) if links else None
    if edge_dist is not None and not any(edge_dist.values()):
        raise ValueError("bayesian_edge requires coloured links from MetaMetro")
    if resolver in ("hybrid", "hybrid_fill"):
        from metamalevich.hybrid import hybrid_vote

        resolved = hybrid_vote(evidence, lengths, similarities, taxdump, fill_only=resolver == "hybrid_fill")
    else:
        resolved = resolve(evidence, edges, resolver, edge_dist=edge_dist)
    return {
        "ok": True,
        "metamalevich": __version__,
        "metametro": metametro.__version__,
        "resolver": resolver,
        "colourings": support,
        "edge_colours_used": edge_dist is not None,
        "n_unitigs": len(lengths),
        "n_links": len(edges),
        "resolved_unitigs": sum(map(bool, resolved.values())),
        "assignments": resolved,
        "profile_fractions": length_profile(resolved, lengths),
    }
