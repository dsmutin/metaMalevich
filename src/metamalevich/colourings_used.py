"""The ``colourings_used`` block: which MetaMetro colourings a run used (#199).

Each entry describes one colouring:

- ``name``: the MetaMetro colouring name, or the namespace for a palette that
  metaMalevich writes itself.
- ``namespace``: the colour-dictionary namespace the colouring writes, or null.
- ``variant``: the registered colouring name. A variant of a colouring is a
  separate registered name, so the variant is the name itself.
- ``method``: how the colours are produced.
- ``parameters``: the MetaMetro build parameters recorded in the bench
  ``manifest.yaml`` (for ``solve``/``community_solve``, filled with MetaMetro's
  defaults for colourings that ``manifest.yaml`` does not list; for an external
  ``--metametro-bench``, null when the colouring has tunable parameters that
  ``manifest.yaml`` did not record, and ``{}`` when the colouring takes none).
- ``source``: ``{"tool": "metametro", "version", "commit"}`` (read from the
  bench ``manifest.yaml`` when present) or
  ``{"tool": "metamalevich", "module"}``.
- ``status``: ``applied`` or ``skipped``.
- ``n_colour_ids``: colour ids of that namespace in the colour dictionary (for
  ``as_built``, all colour ids on the graph), or null when the graph was not
  loaded.
"""

from __future__ import annotations

from pathlib import Path
from typing import Iterable, Sequence

_METHODS = {
    "as_built": "keep colours already on the graph",
    "read_depth": "read depth per sample",
    "composition_kmeans": "k-means of k-mer composition features",
    "kraken2": "Kraken2 classification",
    "kaiju": "Kaiju classification",
    "metax": "Metax classification",
    "functional": "Functional annotation (DIAMOND)",
    "evidence_support": "Cross-assembly coverage support",
    "evidence_group": "Cross-assembly evidence group",
    "evidence_edge": "Cross-assembly edge confirmation",
    "assembly_source": "Cross-assembly provenance",
    "decaying": "decaying leak of a neighbour colour layer",
    "read_accession": "read accessions",
    "coverage": "node coverage",
    "entropy": "sequence entropy",
    "edge_average": "edge colour from incident vertex distributions",
    "edge_decaying": "decaying edge colour",
}

_DEFAULT_PARAMETERS = {
    "read_depth": {"min_vertex_depth": 1, "min_edge_kmer_density": 2},
    "composition_kmeans": {"composition_k": 4, "composition_n_clusters": 8, "composition_seed": 0},
    "decaying": {"decay": 0.5, "decay_iterations": 4, "decay_threshold": 0.5},
    "edge_average": {"edge_colouring_mode": "average", "edge_colouring_threshold": 0.5},
    "edge_decaying": {"decay": 0.5, "decay_iterations": 4, "decay_threshold": 0.5},
}


def load_bench_manifest(bench_dir: Path | None) -> dict | None:
    """Read MetaMetro's ``manifest.yaml`` from ``bench_dir``, or None if absent."""
    if bench_dir is None:
        return None
    path = Path(bench_dir) / "manifest.yaml"
    if not path.is_file():
        return None
    import yaml

    data = yaml.safe_load(path.read_text(encoding="utf-8"))
    return data if isinstance(data, dict) else None


def metametro_source() -> dict:
    from metamalevich.solve import _metametro_commit, _metametro_version

    return {"tool": "metametro", "version": _metametro_version(), "commit": _metametro_commit()}


def manifest_source(manifest: dict | None, *, fallback_to_installed: bool = True) -> dict:
    """Return the MetaMetro source from ``manifest.yaml`` when present."""
    if isinstance(manifest, dict) and ("metametro_version" in manifest or "metametro_commit" in manifest):
        return {
            "tool": "metametro",
            "version": manifest.get("metametro_version"),
            "commit": manifest.get("metametro_commit"),
        }
    if fallback_to_installed:
        return metametro_source()
    return {"tool": "metametro", "version": None, "commit": None}


def manifest_parameters(name: str, manifest: dict | None, *, assume_defaults: bool = True) -> dict | None:
    """Return colouring parameters from ``manifest.yaml``, or defaults when built here."""
    if name == "composition_kmeans":
        params: dict = dict(_DEFAULT_PARAMETERS[name]) if assume_defaults else {}
        if isinstance(manifest, dict):
            features = manifest.get("features")
            if isinstance(features, dict) and features.get("kmer_k") is not None:
                params["composition_k"] = features["kmer_k"]
            if manifest.get("composition_n_clusters") is not None:
                params["composition_n_clusters"] = manifest["composition_n_clusters"]
            if manifest.get("composition_seed") is not None:
                params["composition_seed"] = manifest["composition_seed"]
        return params if params else None
    if name == "edge_average":
        params = dict(_DEFAULT_PARAMETERS[name]) if assume_defaults else {}
        if isinstance(manifest, dict):
            edge = manifest.get("edge_colouring")
            if isinstance(edge, dict):
                if edge.get("mode") is not None:
                    params["edge_colouring_mode"] = edge["mode"]
                if edge.get("threshold") is not None:
                    params["edge_colouring_threshold"] = edge["threshold"]
        return params if params else None
    if name in _DEFAULT_PARAMETERS:
        return dict(_DEFAULT_PARAMETERS[name]) if assume_defaults else None
    return {}


def resolve_bench_tokens(tokens: Sequence[str], manifest: dict | None) -> list[str]:
    """Map namespace tokens in ``--metametro-bench`` to the colouring names in ``manifest.yaml``."""
    from metametro.bench.colourings import colouring_namespace, registered_names

    registered = set(registered_names())
    manifest_names = [str(name) for name in (manifest or {}).get("colourings") or []]
    by_namespace: dict[str, str] = {}
    for name in manifest_names:
        namespace = colouring_namespace(name)
        if namespace and namespace not in by_namespace:
            by_namespace[namespace] = name
    resolved: list[str] = []
    for token in tokens:
        token = str(token)
        if token in registered:
            resolved.append(token)
        else:
            resolved.append(by_namespace.get(token, token))
    return resolved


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
    manifest: dict | None = None,
    assume_defaults: bool = True,
) -> list[dict]:
    """Describe applied MetaMetro colourings, then requested ones that were not applied."""
    source = source or manifest_source(manifest, fallback_to_installed=assume_defaults)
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
                "parameters": manifest_parameters(name, manifest, assume_defaults=assume_defaults),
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
                "parameters": manifest_parameters(name, manifest, assume_defaults=assume_defaults),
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
