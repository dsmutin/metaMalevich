"""Guardrail preventing ground-truth or simulated taxon ids from entering trainable model inputs."""

from __future__ import annotations

import re
from collections.abc import Iterable, Mapping

_CAMEL_BOUNDARY = re.compile(r"(?<=[a-z0-9])(?=[A-Z])")

FORBIDDEN_KEY_PATTERN = re.compile(
    r"(^|[_\-.])(truth|ground_truth|gold|sim|simulated|simulation|minimap|true_taxon|true_label|label_true|y_true|gold_taxon|target_taxon)($|[_\-.])",
    re.IGNORECASE,
)

FORBIDDEN_EXACT_KEYS = frozenset(
    {
        "truth",
        "ground_truth",
        "gold",
        "gold_taxon",
        "gold_taxon_id",
        "gold_label",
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
        "label_true",
        "y_true",
        "true_taxon",
        "true_taxon_id",
    }
)


class TruthLeakageError(ValueError):
    """Raised when ground-truth or simulated taxon labels appear in trainable model inputs."""


def _is_forbidden_key(key: str) -> bool:
    snake = _CAMEL_BOUNDARY.sub("_", key.strip()).lower()
    if snake in FORBIDDEN_EXACT_KEYS:
        return True
    return bool(FORBIDDEN_KEY_PATTERN.search(snake))


def _scan_mapping(mapping: Mapping[str, object], prefix: str, violations: list[str]) -> None:
    for key, val in mapping.items():
        key_str = str(key)
        path = f"{prefix}.{key_str}"
        if _is_forbidden_key(key_str):
            violations.append(path)
        if isinstance(val, Mapping):
            _scan_mapping(val, path, violations)


def _matches_truth_value(val: object, truth_val: object) -> bool:
    if val == truth_val:
        return True
    if isinstance(val, (int, str)) and isinstance(truth_val, (int, str)):
        return str(val).strip() == str(truth_val).strip()
    return False


def require_no_truth_leakage(
    *,
    feature_names: Iterable[str] = (),
    node_attributes: Mapping[str, Mapping[str, object]] | None = None,
    edges: Iterable[Mapping[str, object]] = (),
    forbidden_values: Mapping[str, object] | None = None,
) -> None:
    """Validate that no truth or simulated taxon label enters features, nodes, or edges."""
    violations: list[str] = []

    for name in feature_names:
        if _is_forbidden_key(str(name)):
            violations.append(f"feature:{name}")

    if node_attributes:
        for node_id, attrs in node_attributes.items():
            _scan_mapping(attrs, f"node[{node_id}]", violations)

    for idx, edge in enumerate(edges):
        _scan_mapping(edge, f"edge[{idx}]", violations)

    if forbidden_values and node_attributes:
        for node_id, truth_val in forbidden_values.items():
            attrs = node_attributes.get(node_id)
            if not attrs:
                continue
            for key, val in attrs.items():
                norm = _CAMEL_BOUNDARY.sub("_", str(key).strip()).lower()
                if norm in {"taxon_id", "taxid", "label", "y"} and _matches_truth_value(val, truth_val):
                    violations.append(f"node[{node_id}].{key}==simulated_truth")

    if violations:
        joined = ", ".join(sorted(set(violations)))
        raise TruthLeakageError(f"Truth/simulated label leakage detected in model inputs: {joined}")
