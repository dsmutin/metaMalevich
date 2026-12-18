"""Guardrail preventing ground-truth or simulated taxon ids from entering trainable model inputs."""

from __future__ import annotations

import re
from collections.abc import Iterable, Mapping

FORBIDDEN_KEY_PATTERN = re.compile(
    r"(^|[_\-.])(truth|ground_truth|gold|sim|simulated|simulation|minimap|true_taxon|true_label|gold_taxon|target_taxon)($|[_\-.])",
    re.IGNORECASE,
)

FORBIDDEN_EXACT_KEYS = frozenset(
    {
        "truth",
        "ground_truth",
        "gold",
        "gold_taxon",
        "gold_taxon_id",
        "truth_taxon",
        "truth_taxon_id",
        "simulated_taxon",
        "simulated_taxon_id",
        "sim_taxon_id",
        "sim_taxid",
        "minimap_truth",
        "minimap_taxon_id",
        "minimap_genus",
        "true_label",
        "true_taxon",
        "true_taxon_id",
    }
)


class TruthLeakageError(ValueError):
    """Raised when ground-truth or simulated taxon labels appear in trainable model inputs."""


def _is_forbidden_key(key: str) -> bool:
    norm = key.strip().lower()
    if norm in FORBIDDEN_EXACT_KEYS:
        return True
    return bool(FORBIDDEN_KEY_PATTERN.search(norm))


def require_no_truth_leakage(
    *,
    feature_names: Iterable[str] = (),
    node_attributes: Mapping[str, Mapping[str, object]] | None = None,
    edges: Iterable[Mapping[str, object]] = (),
    forbidden_values: Mapping[str, object] | None = None,
) -> None:
    """Validate that no truth or simulated taxon label enters features, nodes, or edges.

    Checks:
    - ``feature_names`` against forbidden truth/gold/simulated/minimap key patterns.
    - Every key in each node's attribute mapping in ``node_attributes``.
    - Every key in each edge dictionary in ``edges``.
    - Optional ``forbidden_values`` (e.g. a per-node simulated taxon id map): if any
      node attribute stores the exact truth dict or a scalar key named like a taxon
      label matching a forbidden truth tag, raises ``TruthLeakageError``.
    """
    violations: list[str] = []

    for name in feature_names:
        if _is_forbidden_key(str(name)):
            violations.append(f"feature:{name}")

    if node_attributes:
        for node_id, attrs in node_attributes.items():
            for key in attrs:
                if _is_forbidden_key(str(key)):
                    violations.append(f"node[{node_id}].{key}")

    for idx, edge in enumerate(edges):
        for key in edge:
            if _is_forbidden_key(str(key)):
                violations.append(f"edge[{idx}].{key}")

    if forbidden_values and node_attributes:
        for node_id, truth_val in forbidden_values.items():
            attrs = node_attributes.get(node_id)
            if not attrs:
                continue
            for key, val in attrs.items():
                if key.strip().lower() in {"taxon_id", "taxid", "label", "y"} and val == truth_val:
                    violations.append(f"node[{node_id}].{key}==simulated_truth")

    if violations:
        joined = ", ".join(sorted(set(violations)))
        raise TruthLeakageError(f"Truth/simulated label leakage detected in model inputs: {joined}")
