"""Length-weighted taxonomic profile from node posteriors.

Shared nodes contribute to every taxon in proportion to the posterior.
The profile does not replace that posterior with a hard label unless the
caller already passed a hard distribution.
"""

from __future__ import annotations

import math

from metamalevich.resolve import argmax_taxon
from metamalevich.taxonomy import Taxonomy


def _partition(distribution: dict[int, float], *, shared_floor: float = 0.1, ambiguous_ceiling: float = 0.5) -> str:
    if not distribution:
        return "unclassified"
    _taxon, top = argmax_taxon(distribution)
    ordered = sorted(distribution.values(), reverse=True)
    second = ordered[1] if len(ordered) > 1 else 0.0
    if top < ambiguous_ceiling:
        return "ambiguous"
    if second >= shared_floor:
        return "shared"
    return "unique"


def profile_nodes(
    distributions: dict[str, dict[int, float]],
    lengths: dict[str, int],
    taxonomy: Taxonomy,
    *,
    node_reads: dict[str, float] | None = None,
    unmapped_reads: float = 0.0,
    node_coverage: dict[str, float] | None = None,
) -> tuple[list[dict], dict]:
    """Build the abundance table and a small unclassified summary.

    ``estimated_abundance`` is assigned bases. ``relative_abundance`` divides
    by the sum of node lengths, so unclassified bases remain in the total.

    Each taxon row also carries an analytical 95% posterior interval
    (``abundance_ci_low``, ``abundance_ci_high``, ``relative_abundance_ci_low``,
    ``relative_abundance_ci_high``) computed from the independent-node Bernoulli
    variance ``sum_i L_i**2 * p_i * (1 - p_i)`` with ``z = 1.959963984540054``,
    clamped to ``[0, total_length]`` (and ``[0, 1]`` for relative abundance).
    """
    bases: dict[int, float] = {}
    unique: dict[int, float] = {}
    shared: dict[int, float] = {}
    ambiguous: dict[int, float] = {}
    confidence_mass: dict[int, float] = {}
    confidence_bases: dict[int, float] = {}
    variance: dict[int, float] = {}
    reads_by_taxon: dict[int, float] = {}
    total_length = 0.0
    unclassified_bases = 0.0
    if unmapped_reads < 0:
        raise ValueError(f"negative unmapped_reads: {unmapped_reads}")
    unclassified_reads: float | int = float(unmapped_reads) if node_reads is not None else 0
    for node_id, distribution in distributions.items():
        length = int(lengths.get(node_id, 0))
        if length < 0:
            raise ValueError(f"negative length for {node_id}")
        cov = float(node_coverage.get(node_id, 1.0)) if node_coverage is not None else 1.0
        if not math.isfinite(cov) or cov < 0:
            raise ValueError(f"invalid coverage for {node_id}: {cov}")
        weight = float(length) * cov
        n_reads = float(node_reads.get(node_id, 0.0)) if node_reads is not None else 0.0
        if n_reads < 0:
            raise ValueError(f"negative read count for {node_id}")
        total_length += weight
        kind = _partition(distribution)
        if kind == "unclassified" or not distribution:
            unclassified_bases += weight
            if node_reads is not None:
                unclassified_reads += n_reads
            continue
        assigned = 0.0
        for taxon_id, prob in distribution.items():
            if prob <= 0 or taxon_id == 0:
                continue
            portion = prob * weight
            assigned += prob
            bases[taxon_id] = bases.get(taxon_id, 0.0) + portion
            if node_reads is not None:
                reads_by_taxon[taxon_id] = reads_by_taxon.get(taxon_id, 0.0) + prob * n_reads
            confidence_mass[taxon_id] = confidence_mass.get(taxon_id, 0.0) + portion
            confidence_bases[taxon_id] = confidence_bases.get(taxon_id, 0.0) + weight
            p_clamped = min(max(prob, 0.0), 1.0)
            variance[taxon_id] = variance.get(taxon_id, 0.0) + (weight * weight) * p_clamped * (1.0 - p_clamped)
            if kind == "unique":
                unique[taxon_id] = unique.get(taxon_id, 0.0) + portion
            elif kind == "shared":
                shared[taxon_id] = shared.get(taxon_id, 0.0) + portion
            else:
                ambiguous[taxon_id] = ambiguous.get(taxon_id, 0.0) + portion
        remainder = max(0.0, 1.0 - assigned)
        unclassified_bases += remainder * weight
        if node_reads is not None:
            unclassified_reads += remainder * n_reads
    denominator = float(total_length) if total_length else 1.0
    rows = []
    z_95 = 1.959963984540054
    for taxon_id in sorted(bases):
        assigned_bases = bases[taxon_id]
        conf_den = confidence_bases.get(taxon_id, 0.0)
        sigma = math.sqrt(max(variance.get(taxon_id, 0.0), 0.0))
        ci_low = max(0.0, assigned_bases - z_95 * sigma)
        ci_high = min(float(total_length), assigned_bases + z_95 * sigma)
        rows.append(
            {
                "taxon_id": taxon_id,
                "rank": taxonomy.rank(taxon_id),
                "name": taxonomy.name(taxon_id),
                "estimated_abundance": assigned_bases,
                "relative_abundance": assigned_bases / denominator,
                "assigned_bases": assigned_bases,
                "assigned_reads": reads_by_taxon.get(taxon_id, 0.0) if node_reads is not None else 0,
                "unique_bases": unique.get(taxon_id, 0.0),
                "shared_bases": shared.get(taxon_id, 0.0),
                "ambiguous_bases": ambiguous.get(taxon_id, 0.0),
                "confidence": (confidence_mass[taxon_id] / conf_den) if conf_den else 0.0,
                "abundance_ci_low": ci_low,
                "abundance_ci_high": ci_high,
                "relative_abundance_ci_low": ci_low / denominator,
                "relative_abundance_ci_high": ci_high / denominator,
            }
        )
    summary = {
        "total_bases": total_length,
        "unclassified_bases": unclassified_bases,
        "unclassified_reads": unclassified_reads,
        "unclassified_fraction": unclassified_bases / denominator if total_length else 0.0,
        "read_weight": "node_reads" if node_reads is not None else "unused",
        "weight": "node_length * coverage" if node_coverage is not None else "node_length",
    }
    return rows, summary


def length_profile(
    resolved: dict[str, dict[int, float]], lengths: dict[str, int]
) -> dict[int, float]:
    """Length-weighted sum of resolved distributions. Unresolved length is taxon 0."""
    mass: dict[int, float] = {}
    for unitig_id, length in lengths.items():
        weights = resolved.get(unitig_id) or {}
        total = sum(value for value in weights.values() if value > 0)
        if total <= 0:
            mass[0] = mass.get(0, 0.0) + length
            continue
        for taxon, value in weights.items():
            if value > 0:
                mass[taxon] = mass.get(taxon, 0.0) + length * value / total
    grand = sum(mass.values())
    if grand <= 0:
        return {}
    return {taxon: mass[taxon] / grand for taxon in sorted(mass, key=lambda key: (-mass[key], key))}
