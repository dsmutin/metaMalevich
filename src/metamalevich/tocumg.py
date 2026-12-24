"""Load a MetaMetro ToCUMG and read its colour layers and optional colour weights."""

from __future__ import annotations

import math
from pathlib import Path
from typing import Sequence

from metametro.bench import load_bench_cdbg
from metametro.bench.colourings import colouring_namespace
from metametro.formats.cdbg.model import Cdbg


def load_selected(bench_dir: Path, colourings: Sequence[str] | None = None) -> Cdbg:
    """Return the CDBG from a ``benchbuild`` directory, filtered by colouring names.

    Each token is a MetaMetro colouring name (``kraken2``, ``decaying``,
    ``composition_kmeans``) or a colour-dictionary namespace (``taxon``,
    ``sample``). An empty list keeps every layer.
    """
    names = [str(name) for name in colourings or ()]
    if not names:
        return load_bench_cdbg(Path(bench_dir))
    namespaces: list[str] = []
    for name in names:
        mapped = colouring_namespace(name)
        token = mapped if mapped else name
        if token not in namespaces:
            namespaces.append(token)
    return load_bench_cdbg(Path(bench_dir), namespaces=namespaces)


def _namespace_taxon_map(graph: Cdbg, namespace: str) -> dict[int, int]:
    """Map colour ids in ``namespace`` to integer NCBI taxon ids."""
    taxon_of: dict[int, int] = {}
    for row in graph.colors or []:
        if str(row.get("namespace")) != namespace:
            continue
        colour = str(row.get("color_id", "")).strip()
        value = str(row.get("value", "")).strip()
        if not value.isdigit():
            raise ValueError(f"{namespace} colour {colour} has a non-taxid value {value!r}")
        taxon_of[int(colour)] = int(value)
    return taxon_of


def node_colour_distributions(graph: Cdbg, namespace: str = "kraken2") -> dict[str, dict[int, float]]:
    """Return per-unitig normalized taxon distributions from ``graph``.

    When ``graph.color_weights`` carries positive weights for ``namespace`` on
    a unitig (directly by ``unitig_id`` or mapped from CFA ``node_id`` through
    ``graph.mapping`` / ``unitig.members``), those weights are aggregated by
    member length and normalized to sum to 1.0. Otherwise, a unitig with taxa
    in ``namespace`` receives uniform mass ``1 / len(taxa)``.
    """
    taxon_of = _namespace_taxon_map(graph, namespace)
    unitig_ids = {unitig.unitig_id for unitig in graph.unitigs}

    cfa_to_unitig: dict[str, tuple[str, float]] = {}
    for entry in graph.mapping or []:
        scale = float(entry.length) if getattr(entry, "length", 0) and entry.length > 0 else 1.0
        cfa_to_unitig[str(entry.cfa_node_id)] = (str(entry.unitig_id), scale)
    if not cfa_to_unitig:
        for unitig in graph.unitigs:
            for member in getattr(unitig, "members", ()) or ():
                cfa_to_unitig[str(member)] = (unitig.unitig_id, 1.0)

    raw_weights: dict[str, dict[int, float]] = {}
    for row in graph.color_weights or []:
        if str(row.get("target_type", "")) != "node":
            continue
        try:
            cid = int(row["color_id"])
            weight = float(row["weight"])
        except (KeyError, TypeError, ValueError):
            continue
        taxon = taxon_of.get(cid)
        if taxon is None or taxon == 0 or not math.isfinite(weight) or weight <= 0.0:
            continue
        target_id = str(row.get("target_id", ""))
        if target_id in cfa_to_unitig:
            uid, scale = cfa_to_unitig[target_id]
        elif target_id in unitig_ids:
            uid, scale = target_id, 1.0
        else:
            continue
        bucket = raw_weights.setdefault(uid, {})
        bucket[taxon] = bucket.get(taxon, 0.0) + weight * scale

    distributions: dict[str, dict[int, float]] = {}
    for unitig in graph.unitigs:
        taxa: list[int] = []
        for colour_id in unitig.color_ids:
            taxon = taxon_of.get(int(colour_id))
            if taxon is not None and taxon != 0 and taxon not in taxa:
                taxa.append(taxon)
        if not taxa:
            distributions[unitig.unitig_id] = {}
            continue
        weighted = {t: raw_weights.get(unitig.unitig_id, {}).get(t, 0.0) for t in taxa}
        total = sum(weighted.values())
        if total > 0.0:
            distributions[unitig.unitig_id] = {t: w / total for t, w in weighted.items() if w > 0.0}
        else:
            share = 1.0 / len(taxa)
            distributions[unitig.unitig_id] = {taxon: share for taxon in taxa}
    return distributions


def edge_colour_distributions(graph: Cdbg, namespace: str = "kraken2") -> dict[str, dict[int, float]]:
    """Return per-link normalized taxon distributions from ``graph``.

    Reads positive ``target_type == "edge"`` rows from ``graph.color_weights``
    matched by ``link.link_id``, falling back to uniform mass across ``link.color_ids``
    in ``namespace`` when no weights are present.

    Note: this is a helper for future edge-weighted resolution; ``solve``
    currently assigns uniform unit weight (``1.0``) to graph edges.
    """
    taxon_of = _namespace_taxon_map(graph, namespace)
    link_ids = {link.link_id for link in graph.links}

    raw_weights: dict[str, dict[int, float]] = {}
    for row in graph.color_weights or []:
        if str(row.get("target_type", "")) != "edge":
            continue
        target_id = str(row.get("target_id", ""))
        if target_id not in link_ids:
            continue
        try:
            cid = int(row["color_id"])
            weight = float(row["weight"])
        except (KeyError, TypeError, ValueError):
            continue
        taxon = taxon_of.get(cid)
        if taxon is None or taxon == 0 or not math.isfinite(weight) or weight <= 0.0:
            continue
        bucket = raw_weights.setdefault(target_id, {})
        bucket[taxon] = bucket.get(taxon, 0.0) + weight

    distributions: dict[str, dict[int, float]] = {}
    for link in graph.links:
        taxa: list[int] = []
        for colour_id in link.color_ids:
            taxon = taxon_of.get(int(colour_id))
            if taxon is not None and taxon != 0 and taxon not in taxa:
                taxa.append(taxon)
        if not taxa:
            distributions[link.link_id] = {}
            continue
        weighted = {t: raw_weights.get(link.link_id, {}).get(t, 0.0) for t in taxa}
        total = sum(weighted.values())
        if total > 0.0:
            distributions[link.link_id] = {t: w / total for t, w in weighted.items() if w > 0.0}
        else:
            share = 1.0 / len(taxa)
            distributions[link.link_id] = {taxon: share for taxon in taxa}
    return distributions
