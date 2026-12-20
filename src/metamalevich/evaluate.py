"""Scores against a closed community with known node taxa and abundances."""

from __future__ import annotations

import math

from metamalevich.resolve import argmax_taxon
from metamalevich.taxonomy import Taxonomy, rank_key

PRIMARY_RANK = "G"
SECOND_RANK = "S"
# Solve scores calls and gold at this rank unless the caller sets another one.
DEFAULT_SOLVE_RANK = "species"
SOLVE_RANKS = {"genus": "G", "species": "S", "family": "F"}
SOLVE_RANK_CHOICES = (*SOLVE_RANKS, "deepest")


def _l1(left: dict[int, float], right: dict[int, float]) -> float:
    keys = set(left) | set(right)
    return sum(abs(left.get(key, 0.0) - right.get(key, 0.0)) for key in keys)


def _bray_curtis(left: dict[int, float], right: dict[int, float]) -> float:
    keys = set(left) | set(right)
    union = sum(left.get(key, 0.0) + right.get(key, 0.0) for key in keys)
    if union <= 0:
        return 0.0
    shared = sum(min(left.get(key, 0.0), right.get(key, 0.0)) for key in keys)
    return 1.0 - (2.0 * shared / union)


def _pearson(xs: list[float], ys: list[float]) -> float | None:
    n = len(xs)
    if n < 2:
        return None
    mean_x = sum(xs) / n
    mean_y = sum(ys) / n
    num = sum((x - mean_x) * (y - mean_y) for x, y in zip(xs, ys))
    den_x = math.sqrt(sum((x - mean_x) ** 2 for x in xs))
    den_y = math.sqrt(sum((y - mean_y) ** 2 for y in ys))
    if den_x == 0 or den_y == 0:
        return None
    return num / (den_x * den_y)


def _rank(values: list[float]) -> list[float]:
    order = sorted(range(len(values)), key=lambda index: values[index])
    ranks = [0.0] * len(values)
    start = 0
    while start < len(order):
        end = start
        while end + 1 < len(order) and values[order[end + 1]] == values[order[start]]:
            end += 1
        average = (start + end) / 2.0 + 1.0
        for index in order[start : end + 1]:
            ranks[index] = average
        start = end + 1
    return ranks


def classification_scores(
    predicted: dict[str, dict[int, float]],
    truth: dict[str, int],
) -> dict[str, float | None]:
    """Node-level precision, recall, F1, and accuracy at the supplied taxon ids.

    A node is a true positive for its truth taxon when the argmax matches.
    Macro scores average taxa that appear in the truth. A truth taxon that
    receives no predictions contributes precision, recall, and F1 of 0.
    """
    labels = sorted({taxon_id for taxon_id in truth.values() if taxon_id != 0})
    per_taxon = []
    correct = 0
    used = 0
    for node_id, taxon_id in truth.items():
        if node_id not in predicted:
            continue
        used += 1
        guess, _prob = argmax_taxon(predicted[node_id])
        if guess == taxon_id and taxon_id != 0:
            correct += 1
    for taxon_id in labels:
        tp = fp = fn = 0
        for node_id, true_taxon in truth.items():
            if node_id not in predicted:
                continue
            guess, _prob = argmax_taxon(predicted[node_id])
            if guess == taxon_id and true_taxon == taxon_id:
                tp += 1
            elif guess == taxon_id and true_taxon != taxon_id:
                fp += 1
            elif true_taxon == taxon_id and guess != taxon_id:
                fn += 1
        if (tp + fp) == 0 and (tp + fn) == 0:
            continue
        # A truth species with no predicted nodes scores 0. Dropping it would
        # inflate the macro average toward the species that were predicted.
        precision = tp / (tp + fp) if (tp + fp) else 0.0
        recall = tp / (tp + fn) if (tp + fn) else 0.0
        if precision + recall == 0:
            f1 = 0.0
        else:
            f1 = 2 * precision * recall / (precision + recall)
        per_taxon.append((precision, recall, f1))

    def _mean(index: int) -> float | None:
        if not per_taxon:
            return None
        return sum(row[index] for row in per_taxon) / len(per_taxon)

    return {
        "accuracy": (correct / used) if used else None,
        "precision": _mean(0),
        "recall": _mean(1),
        "f1": _mean(2),
        "n_nodes": float(used),
    }


def abundance_scores(predicted: dict[int, float], truth: dict[int, float]) -> dict[str, float | None]:
    """L1, Bray-Curtis, Pearson, and Spearman on relative abundances.

    ``truth`` is rescaled to sum to 1. ``predicted`` is used as given, so an
    unclassified fraction that was left out of the taxon rows must already be
    included (taxon 0) if it should affect L1.
    """
    truth_sum = sum(truth.values())
    truth_rel = {key: value / truth_sum for key, value in truth.items()} if truth_sum else {}
    pred_rel = {key: float(value) for key, value in predicted.items() if value > 0}
    keys = sorted(set(truth_rel) | set(pred_rel))
    xs = [truth_rel.get(key, 0.0) for key in keys]
    ys = [pred_rel.get(key, 0.0) for key in keys]
    return {
        "l1": _l1(pred_rel, truth_rel),
        "bray_curtis": _bray_curtis(pred_rel, truth_rel),
        "pearson": _pearson(xs, ys),
        "spearman": _pearson(_rank(xs), _rank(ys)),
    }


def neighbour_agreement(edges: list[dict], predicted: dict[str, dict[int, float]]) -> float | None:
    """Fraction of edges whose endpoint argmax taxa are equal and not unclassified.

    These edges are composition neighbours. A smoother that mixes a node with
    its neighbours raises this number by construction, so it is not an
    independent measure of taxonomic correctness.
    """
    if not edges:
        return None
    same = 0
    used = 0
    for edge in edges:
        if edge["source"] not in predicted or edge["target"] not in predicted:
            continue
        used += 1
        left, _ = argmax_taxon(predicted[edge["source"]])
        right, _ = argmax_taxon(predicted[edge["target"]])
        if left != 0 and left == right:
            same += 1
    if used == 0:
        return None
    return same / used


def _share(hits: int, n: int) -> dict:
    """A metric with its denominator."""
    return {"hits": hits, "n": n, "value": hits / n if n else None}


def _rank_share(hits: int, resolved: int, n: int) -> dict:
    """A rank metric: ``value`` and ``recall`` are hits / n, ``precision`` is
    hits / calls resolved at or below the rank, and ``f1`` combines both;
    ``f1`` is 0 when precision and recall are both 0, and null only when
    either is undefined (no resolved call, or n is 0)."""
    recall = hits / n if n else None
    precision = hits / resolved if resolved else None
    # F1 is null only when precision or recall is undefined (no resolved call,
    # or no labelled unitig); resolved calls with no hit give P = R = F1 = 0.
    if precision is None or recall is None:
        f1 = None
    elif precision + recall == 0:
        f1 = 0.0
    else:
        f1 = 2 * precision * recall / (precision + recall)
    return {
        **_share(hits, n),
        "resolved": resolved,
        "precision": precision,
        "recall": recall,
        "f1": f1,
    }


def _above_genus(taxonomy: Taxonomy, taxon_id: int) -> bool:
    """True when the call is coarser than genus.

    A standard rank above genus is above genus. TAXDUMP ``no rank`` nodes are
    stored as the nearest standard ancestor rank plus the step count, so a
    ``no rank`` node under a species is ``S1`` and is not above genus. A rank
    code that is still outside the ladder is above genus only when the call
    has no genus at or above it.
    """
    if taxon_id not in taxonomy.by_id:
        return False
    key = rank_key(taxonomy.by_id[taxon_id].rank)
    if key[0] >= 0:
        return key < rank_key(PRIMARY_RANK)
    return taxonomy.ancestor_at_rank(taxon_id, PRIMARY_RANK) is None


def rank_metrics(
    calls: dict[str, int],
    gold: dict[str, set[int]],
    taxonomy: Taxonomy,
    primary_rank: str = DEFAULT_SOLVE_RANK,
) -> dict:
    """Score argmax calls against gold taxa after rolling both up to a rank.

    ``calls`` maps a unitig to its argmax taxon (0 when unresolved); ``gold``
    maps each labelled unitig to its gold taxa. Every metric uses the labelled
    unitigs as its denominator. A unitig with several gold taxa is a hit when
    any of them matches. ``primary_rank`` is ``species`` by default, or
    ``genus`` or ``family``. A call coarser than that rank does not match it.
    A lineage hit is gold, a descendant, or an ancestor not above genus.

    - ``genus``: the call and the gold roll up to the same genus.
      ``genus`` and ``species`` also carry ``resolved`` (calls at or below
      that rank), ``precision`` (hits / resolved), ``recall`` (hits / n,
      the same as ``value``), and ``f1``.
    - ``species`` (primary by default): the call rolls up to a gold species.
      A genus call never does; a strain or other node below species rolls up
      to its species.
    - ``lineage``: the call is a gold taxon, a descendant of gold, or an
      ancestor of gold that is not above genus. ``lineage_descendant`` counts
      the lineage hits that are descendants only (for example a strain call
      on species gold). ``lineage_above_genus`` counts calls that are
      ancestors of gold that are above genus and did not earn a lineage hit:
      a standard rank coarser than genus, or a rank code outside the ladder
      with no genus at or above the call. A call that is also gold or a
      descendant of another gold label is a lineage hit and is not counted
      here.
    - ``unresolved``: no call, a call outside the TAXDUMP, or a call with no
      genus at or above it (ranked above genus, or unranked without a genus).
    """
    if primary_rank not in SOLVE_RANK_CHOICES:
        raise ValueError(f"unknown solve rank {primary_rank}; choose one of {', '.join(SOLVE_RANK_CHOICES)}")
    n = len(gold)
    genus = species = lineage = descendant = above_genus = unresolved = 0
    genus_resolved = species_resolved = 0
    family = family_resolved = 0
    deepest = deepest_resolved = 0
    deepest_ranks = {"species": 0, "genus": 0, "family": 0, "unresolved": 0}
    for unitig_id, labels in gold.items():
        call = int(calls.get(unitig_id, 0) or 0)
        call_genus = taxonomy.ancestor_at_rank(call, PRIMARY_RANK)
        call_species = taxonomy.ancestor_at_rank(call, SECOND_RANK)
        call_family = taxonomy.ancestor_at_rank(call, SOLVE_RANKS["family"])
        if call_genus is None:
            unresolved += 1
        else:
            genus_resolved += 1
        if call_species is not None:
            species_resolved += 1
        if call_family is not None:
            family_resolved += 1
        gold_genera = {taxonomy.ancestor_at_rank(label, PRIMARY_RANK) for label in labels} - {None}
        gold_species = {taxonomy.ancestor_at_rank(label, SECOND_RANK) for label in labels} - {None}
        gold_families = {taxonomy.ancestor_at_rank(label, SOLVE_RANKS["family"]) for label in labels} - {None}
        if call_genus is not None and call_genus in gold_genera:
            genus += 1
        if call_species is not None and call_species in gold_species:
            species += 1
        if call_family is not None and call_family in gold_families:
            family += 1
        if call_species is not None:
            call_deepest = "species"
            deepest_ranks["species"] += 1
        elif call_genus is not None:
            call_deepest = "genus"
            deepest_ranks["genus"] += 1
        elif call_family is not None:
            call_deepest = "family"
            deepest_ranks["family"] += 1
        else:
            call_deepest = "unresolved"
            deepest_ranks["unresolved"] += 1
        if call_deepest != "unresolved":
            deepest_resolved += 1
            gold_at_deepest = {
                taxonomy.ancestor_at_rank(label, SOLVE_RANKS[call_deepest]) for label in labels
            } - {None}
            call_at_deepest = taxonomy.ancestor_at_rank(call, SOLVE_RANKS[call_deepest])
            if call_at_deepest is not None and call_at_deepest in gold_at_deepest:
                deepest += 1
        ancestor = call != 0 and any(call in taxonomy.ancestors(label) for label in labels)
        descendant_call = call != 0 and any(label in taxonomy.ancestors(call) for label in labels)
        above = _above_genus(taxonomy, call)
        if call in labels or (ancestor and not above):
            lineage += 1
        elif descendant_call:
            lineage += 1
            descendant += 1
        elif ancestor and above:
            above_genus += 1
    scored = {
        "primary_rank": primary_rank,
        "genus": _rank_share(genus, genus_resolved, n),
        "species": _rank_share(species, species_resolved, n),
        "family": _rank_share(family, family_resolved, n),
        "deepest": {
            **_rank_share(deepest, deepest_resolved, n),
            "ranks": deepest_ranks,
        },
        "lineage": _share(lineage, n),
        "lineage_descendant": _share(descendant, n),
        "lineage_above_genus": _share(above_genus, n),
        "unresolved": _share(unresolved, n),
    }
    return scored
