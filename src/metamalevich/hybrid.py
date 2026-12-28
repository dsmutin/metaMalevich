"""One synchronous composition vote on a supplied, symmetric similarity graph."""

from __future__ import annotations

import csv
from collections import defaultdict
from functools import lru_cache
from math import isfinite
from pathlib import Path

from metametro.bench.scoring import load_taxdump_nodes

from metamalevich.resolve import argmax_taxon


def _links(path: Path, lengths: dict[str, int]):
    """Require one record per orientation. A single unordered pair casts one vote."""
    seen = {}
    with path.open(encoding="utf-8", newline="") as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        fields = rows.fieldnames or []
        if len(set(fields)) != len(fields) or not {"source", "target", "weight"} <= set(fields):
            raise ValueError("similarity TSV requires unique source, target and weight columns")
        for row in rows:
            a, b = row["source"], row["target"]
            if None in row or not row["weight"] or a not in lengths or b not in lengths or a == b:
                raise ValueError(f"invalid similarity endpoints or row at line {rows.line_num}")
            w = float(row["weight"])
            if not isfinite(w) or not 0 <= w <= 1 or (a, b) in seen:
                raise ValueError(f"invalid similarity or duplicate at line {rows.line_num}")
            seen[a, b] = w
    if not seen:
        raise ValueError("empty similarity graph")
    for (a, b), w in seen.items():
        if seen.get((b, a)) != w:
            raise ValueError("expected reciprocal similarities of equal weight")
    return seen


def hybrid_vote(evidence, lengths, similarities: Path, taxdump: Path, *, fill_only: bool = False):
    """Vote by genus then taxid. Only original, confident calls can donate."""
    if set(evidence) != set(lengths) or any(n <= 0 for n in lengths.values()):
        raise ValueError("hybrid vote requires matching unitigs and positive lengths")
    links = _links(similarities, lengths)
    parents, ranks = load_taxdump_nodes(taxdump / "nodes.dmp" if taxdump.is_dir() else taxdump)

    @lru_cache(maxsize=None)
    def genus(t):
        result, seen = None, set()
        while t != 1:
            if t not in parents or t in seen or t <= 0:
                return None
            seen.add(t)
            if ranks.get(t) == "genus":
                result = t
            t = parents[t]
        return result if parents.get(1) == 1 else None

    calls = {node: argmax_taxon(weights) for node, weights in evidence.items()}
    recipients = {node for node, (t, p) in calls.items() if not t or p < 0.50}
    if fill_only:
        recipients = {node for node in recipients if not evidence[node]}
    votes = defaultdict(list)
    for (a, b), similarity in links.items():
        if a not in recipients or similarity < 0.18:
            continue
        taxid, confidence = calls[b]
        if confidence < 0.68 or not taxid:
            continue
        group = genus(taxid)
        if group is not None:
            votes[a].append((group, taxid, similarity * lengths[b]))

    result = {node: dict(weights) for node, weights in evidence.items()}
    for node, neighbours in votes.items():
        by_genus = defaultdict(float)
        for group, _, mass in neighbours:
            by_genus[group] += mass
        winner = argmax_taxon(by_genus)[0]
        by_taxid = defaultdict(float)
        for group, taxid, mass in neighbours:
            if group == winner:
                by_taxid[taxid] += mass
        result[node] = {argmax_taxon(by_taxid)[0]: 1.0}
    return result
