"""The ``colourings_used`` block: which MetaMetro colourings a run used (#199).

Each entry describes one colouring:

- ``name``: the MetaMetro colouring name, or the namespace for a palette that
  metaMalevich writes itself.
- ``namespace``: the colour-dictionary namespace the colouring writes, or null.
- ``variant``: the registered colouring name. A variant of a colouring is a
  separate registered name, so the variant is the name itself.
- ``method``: how the colours are produced.
- ``parameters``: the MetaMetro ``BuildContext`` parameters that colouring reads,
  with the values MetaMetro uses unless the caller changes them.
- ``source``: ``{"tool": "metametro", "version", "commit"}`` or
  ``{"tool": "metamalevich", "module"}``.
- ``status``: ``applied`` or ``skipped``.
- ``n_colour_ids``: colour ids of that namespace in the colour dictionary, or
  null when the graph was not loaded.
"""

from __future__ import annotations

from typing import Iterable, Sequence

_METHODS = {
    "as_built": "keep colours already on the graph",
    "read_depth": "read depth per sample",
    "composition_kmeans": "k-means of k-mer composition features",
    "kraken2": "Kraken2 classification",
    "kaiju": "Kaiju classification",
    "decaying": "decaying leak of a neighbour colour layer",
    "read_accession": "read accessions",
    "coverage": "node coverage",
    "entropy": "sequence entropy",
    "edge_average": "edge colour from incident vertex distributions",
    "edge_decaying": "decaying edge colour",
}

_PARAMETERS = {
    "read_depth": {"min_vertex_depth": 1, "min_edge_kmer_density": 2},
    "composition_kmeans": {"composition_k": 4, "composition_n_clusters": 8, "composition_seed": 0},
    "decaying": {"decay": 0.5, "decay_iterations": 4, "decay_threshold": 0.5},
    "edge_average": {"edge_colouring_mode": "average", "edge_colouring_threshold": 0.5},
    "edge_decaying": {"decay": 0.5, "decay_iterations": 4, "decay_threshold": 0.5},
}


def metametro_source() -> dict:
    from metamalevich.solve import _metametro_commit, _metametro_version

    return {"tool": "metametro", "version": _metametro_version(), "commit": _metametro_commit()}


def _namespace(name: str) -> str | None:
    from metametro.bench.colourings import NAMESPACES, colouring_namespace

    mapped = colouring_namespace(name)
    if mapped is None and name in set(NAMESPACES.values()):
        return name
    return mapped


def colour_id_counts(colors: Iterable[dict] | None) -> dict[str, int]:
    counts: dict[str, set[str]] = {}
    every: set[str] = set()
    for row in colors or []:
        counts.setdefault(str(row["namespace"]), set()).add(str(row["color_id"]))
        every.add(str(row["color_id"]))
    result = {namespace: len(ids) for namespace, ids in counts.items()}
    result[""] = len(every)
    return result


def describe_colourings(
    applied: Sequence[str],
    *,
    requested: Sequence[str] | None = None,
    colors: Iterable[dict] | None = None,
    source: dict | None = None,
) -> list[dict]:
    """Describe applied MetaMetro colourings, then requested ones that were not applied."""
    source = source or metametro_source()
    counts = colour_id_counts(colors) if colors is not None else None
    entries: list[dict] = []
    seen: set[str] = set()
    for name in applied:
        name = str(name)
        if name in seen:
            continue
        seen.add(name)
        namespace = _namespace(name)
        entries.append(
            {
                "name": name,
                "namespace": namespace,
                "variant": name,
                "method": _METHODS.get(name, name),
                "parameters": dict(_PARAMETERS.get(name, {})),
                "source": dict(source),
                "status": "applied",
                "n_colour_ids": None if counts is None else counts.get(namespace or "", 0),
            }
        )
    for name in requested or ():
        name = str(name)
        if name in seen:
            continue
        seen.add(name)
        entries.append(
            {
                "name": name,
                "namespace": _namespace(name),
                "variant": name,
                "method": _METHODS.get(name, name),
                "parameters": dict(_PARAMETERS.get(name, {})),
                "source": dict(source),
                "status": "skipped",
                "n_colour_ids": 0,
            }
        )
    return entries


def describe_taxon_palette(n_colour_ids: int | None = None) -> list[dict]:
    """The single ``taxon`` palette that ``export_tocumg`` writes for bench hypotheses."""
    return [
        {
            "name": "taxon",
            "namespace": "taxon",
            "variant": "tca-kmer-probability-sum",
            "method": "kraken2 k-mer counts rolled to species, aggregation=probability_sum",
            "parameters": {},
            "source": {"tool": "metamalevich", "module": "metamalevich.bridge.export_tocumg"},
            "status": "applied",
            "n_colour_ids": n_colour_ids,
        }
    ]
