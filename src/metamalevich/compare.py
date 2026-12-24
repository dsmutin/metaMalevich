"""Reproducible comparison of metaMalevich resolvers against the raw Kraken 2 baseline."""

from __future__ import annotations

from collections import defaultdict
from pathlib import Path
from typing import Sequence

from .solve import (
    DEFAULT_SOLVE_RANK,
    RESOLVERS,
    TAXONOMIC_COLOURING,
    _gold_metrics,
    _length_profile,
    _resolve_built,
    _write_assignments,
    _write_profile,
)
from .taxonomy import Taxonomy, parse_taxdump
from .tocumg import load_selected

RAW_KRAKEN2_LABEL = "raw_kraken2"
DEFAULT_COMPARE_RESOLVERS: tuple[str, ...] = (
    "hard",
    "probability_sum",
    "genus_plurality",
    "gated_neighbour",
    "path_consensus",
)


def parse_raw_kraken2_calls(kraken_output: Path) -> dict[str, int]:
    """Parse Kraken 2 standard output and return ``{node_id: taxid}`` from column 3.

    Unclassified rows (column 1 != ``'C'`` or taxid <= 0) map to ``0``.
    """
    path = Path(kraken_output)
    if not path.is_file():
        raise FileNotFoundError(f"Kraken 2 output file not found: {path}")
    calls: dict[str, int] = {}
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) < 3:
                continue
            status, seq_id, raw_taxid = parts[0], parts[1], parts[2]
            if status == "C" and raw_taxid.isdigit() and int(raw_taxid) > 0:
                calls[seq_id] = int(raw_taxid)
            else:
                calls[seq_id] = 0
    return calls


def _raw_kraken2_distributions(
    bench_dir: Path,
    kraken_output: Path,
) -> tuple[object, dict[str, dict[int, float]], dict[str, int]]:
    """Build length-weighted unitig distributions from raw Kraken 2 column-3 calls."""
    from metametro.formats.cfa.io import load_cfa

    graph = load_selected(bench_dir, (TAXONOMIC_COLOURING,))
    cfa = load_cfa(bench_dir / "cfa")
    calls = parse_raw_kraken2_calls(kraken_output)

    cfa_lengths = {nid: len(seq) for nid, seq in cfa.sequences.items()}
    lengths = {u.unitig_id: len(u.sequence) for u in graph.unitigs}
    distributions: dict[str, dict[int, float]] = {}

    for unitig in graph.unitigs:
        weights: dict[int, float] = defaultdict(float)
        members = unitig.members or (unitig.unitig_id,)
        for member in members:
            tid = calls.get(member, 0)
            if tid > 0:
                w = float(cfa_lengths.get(member, max(len(unitig.sequence), 1)))
                weights[tid] += w
        total = sum(weights.values())
        if total > 0.0:
            distributions[unitig.unitig_id] = {tid: w / total for tid, w in sorted(weights.items())}
        else:
            distributions[unitig.unitig_id] = {}

    return graph, distributions, lengths


def _extract_flat_metrics(metrics: dict | None) -> dict[str, float | int | None]:
    """Pull comparable classification and profiling scalars from a solve metrics dict."""
    if not metrics:
        return {
            "labelled": None,
            "species_hits": None,
            "species_f1": None,
            "genus_hits": None,
            "genus_f1": None,
            "family_hits": None,
            "deepest_recall": None,
            "unresolved": None,
            "genus_profile_l1": None,
            "exact_profile_l1": None,
        }
    species = metrics.get("species") or {}
    genus = metrics.get("genus") or {}
    family = metrics.get("family") or {}
    deepest = metrics.get("deepest") or {}
    unresolved = metrics.get("unresolved") or {}
    profile_genus = metrics.get("profile_genus") or {}
    exact = metrics.get("exact") or {}
    return {
        "labelled": metrics.get("n_labelled_unitigs"),
        "species_hits": species.get("hits"),
        "species_f1": species.get("f1"),
        "genus_hits": genus.get("hits"),
        "genus_f1": genus.get("f1"),
        "family_hits": family.get("hits"),
        "deepest_recall": deepest.get("value"),
        "unresolved": unresolved.get("hits"),
        "genus_profile_l1": profile_genus.get("l1"),
        "exact_profile_l1": exact.get("l1"),
    }


def _delta(value: float | int | None, base: float | int | None) -> float | int | None:
    if value is None or base is None:
        return None
    if isinstance(value, int) and isinstance(base, int):
        return value - base
    return float(value) - float(base)


def _profile_l1(left: dict[str, float], right: dict[str, float]) -> float:
    keys = set(left) | set(right)
    return sum(abs(float(left.get(k, 0.0)) - float(right.get(k, 0.0))) for k in keys)


def _compute_deltas(
    metrics: dict[str, float | int | None],
    baseline: dict[str, float | int | None],
) -> dict[str, float | int | None]:
    return {
        "species_hits": _delta(metrics["species_hits"], baseline["species_hits"]),
        "species_f1": _delta(metrics["species_f1"], baseline["species_f1"]),
        "genus_hits": _delta(metrics["genus_hits"], baseline["genus_hits"]),
        "genus_f1": _delta(metrics["genus_f1"], baseline["genus_f1"]),
        "family_hits": _delta(metrics["family_hits"], baseline["family_hits"]),
        "deepest_recall": _delta(metrics["deepest_recall"], baseline["deepest_recall"]),
        "unresolved": _delta(metrics["unresolved"], baseline["unresolved"]),
        "genus_profile_l1": _delta(metrics["genus_profile_l1"], baseline["genus_profile_l1"]),
        "exact_profile_l1": _delta(metrics["exact_profile_l1"], baseline["exact_profile_l1"]),
    }


def compute_colouring_stability(rows: Sequence[dict], resolvers: Sequence[str]) -> dict[str, dict]:
    """Compare each resolver's profiles and metrics across colouring sets against the first set."""
    stability: dict[str, dict] = {}
    for resolver in resolvers:
        r_rows = [row for row in rows if row["resolver"] == resolver]
        if not r_rows:
            continue
        ref_profile = r_rows[0]["profile_fractions"]
        ref_metrics = r_rows[0]["metrics"]
        all_solved = all(bool(row["solved"]) for row in r_rows)
        max_l1 = 0.0
        metrics_match = True
        for other in r_rows[1:]:
            diff = _profile_l1(ref_profile, other["profile_fractions"])
            if diff > max_l1:
                max_l1 = diff
            for key, val in ref_metrics.items():
                oval = other["metrics"].get(key)
                if val is None or oval is None:
                    if val != oval:
                        metrics_match = False
                elif abs(float(val) - float(oval)) > 1e-9:
                    metrics_match = False
        stability[resolver] = {
            "n_colouring_sets": len(r_rows),
            "all_solved": all_solved,
            "stable": metrics_match and max_l1 <= 1e-9,
            "max_profile_l1_diff": max_l1,
        }
    return stability


def compare_bench_against_kraken2(
    bench_dir: Path,
    taxonomy: Taxonomy,
    *,
    kraken_output: Path,
    workdir: Path,
    resolvers: Sequence[str] = DEFAULT_COMPARE_RESOLVERS,
    colouring_sets: Sequence[Sequence[str]] = ((TAXONOMIC_COLOURING,),),
    rank: str = DEFAULT_SOLVE_RANK,
) -> dict:
    """Compare metaMalevich resolvers against the raw Kraken 2 column-3 baseline.

    Scores the raw Kraken 2 classified call (column 3 of ``kraken_output``) on
    the bench's unitigs using the same ``solve._gold_metrics`` scorer, then runs
    each metaMalevich resolver on every requested colouring set, computes deltas
    versus ``raw_kraken2``, and checks profile/metric invariance across
    colouring sets.

    Note: ``solve._resolve_built`` currently reads only the ``kraken2``
    taxonomic colouring namespace, so invariance across colouring sets that add
    non-taxonomic layers (e.g. ``composition_kmeans``, ``decaying``) verifies by
    construction that extra layers do not perturb taxonomic resolution.
    """
    chosen_resolvers = [str(r) for r in resolvers]
    if not chosen_resolvers:
        raise ValueError("resolvers must not be empty")
    unknown_resolvers = [r for r in chosen_resolvers if r not in RESOLVERS]
    if unknown_resolvers:
        raise ValueError(f"unknown resolver(s): {', '.join(unknown_resolvers)}")

    chosen_sets = [tuple(str(c) for c in cs) for cs in colouring_sets]
    if not chosen_sets:
        raise ValueError("colouring_sets must not be empty")
    for cs in chosen_sets:
        if not cs or TAXONOMIC_COLOURING not in cs:
            raise ValueError(f"each colouring set must include {TAXONOMIC_COLOURING!r}; got {list(cs)!r}")

    bench_path = Path(bench_dir)
    kraken_path = Path(kraken_output)
    work_path = Path(workdir)

    # 1. Raw Kraken 2 baseline directly from column 3 of kraken_output.
    graph, raw_dist, lengths = _raw_kraken2_distributions(bench_path, kraken_path)
    raw_dest = work_path / RAW_KRAKEN2_LABEL
    raw_dest.mkdir(parents=True, exist_ok=True)
    raw_profile = _length_profile(raw_dist, lengths)
    _write_profile(raw_dest / "profile.tsv", raw_profile, taxonomy, RAW_KRAKEN2_LABEL)
    _write_assignments(raw_dest / "assignments.tsv", raw_dist, lengths, taxonomy)
    raw_metrics, raw_reason = _gold_metrics(bench_path, graph, raw_dist, taxonomy, lengths, rank)
    raw_flat = _extract_flat_metrics(raw_metrics)
    raw_row = {
        "colouring_set": [RAW_KRAKEN2_LABEL],
        "colouring_set_label": RAW_KRAKEN2_LABEL,
        "resolver": RAW_KRAKEN2_LABEL,
        "is_baseline": True,
        "solved": raw_metrics is not None,
        "n_unitigs": len(graph.unitigs),
        "n_coloured_unitigs": sum(1 for d in raw_dist.values() if d),
        "colourings_used": [RAW_KRAKEN2_LABEL],
        "profile_fractions": {str(k): float(v) for k, v in raw_profile.items()},
        "metrics": raw_flat,
        "delta_vs_raw_kraken2": _compute_deltas(raw_flat, raw_flat),
    }
    if raw_metrics is None:
        raw_row["metrics_reason"] = raw_reason

    rows: list[dict] = [raw_row]

    # 2. MetaMalevich resolvers across every requested colouring set.
    for set_idx, cs in enumerate(chosen_sets):
        set_label = "+".join(cs)
        for resolver in chosen_resolvers:
            dest = work_path / f"set_{set_idx}_{set_label}" / resolver
            solved = _resolve_built(
                bench_path,
                cs,
                taxonomy,
                resolver,
                dest,
                rank=rank,
            )
            flat = _extract_flat_metrics(solved.get("metrics"))
            entry = {
                "colouring_set": list(cs),
                "colouring_set_label": set_label,
                "resolver": resolver,
                "is_baseline": False,
                "solved": bool(solved["solved"]),
                "n_unitigs": int(solved["n_unitigs"]),
                "n_coloured_unitigs": int(solved["n_coloured_unitigs"]),
                "colourings_used": solved["colourings_used"],
                "profile_fractions": dict(solved["profile_fractions"]),
                "metrics": flat,
                "delta_vs_raw_kraken2": _compute_deltas(flat, raw_flat),
            }
            if solved.get("metrics") is None:
                entry["metrics_reason"] = solved.get("metrics_reason")
            rows.append(entry)

    stability = compute_colouring_stability(rows, chosen_resolvers)

    return {
        "bench_dir": str(bench_path),
        "kraken_output": str(kraken_path),
        "baseline_resolver": RAW_KRAKEN2_LABEL,
        "rank": rank,
        "resolvers": chosen_resolvers,
        "colouring_sets": [list(cs) for cs in chosen_sets],
        "rows": rows,
        "stability": stability,
    }


def compare_synthetic_bench(
    bench_name: str,
    *,
    workdir: Path,
    kraken_output: Path,
    taxdump_dir: Path,
    resolvers: Sequence[str] = DEFAULT_COMPARE_RESOLVERS,
    colouring_sets: Sequence[Sequence[str]] = (
        ("kraken2",),
        ("kraken2", "composition_kmeans", "decaying"),
    ),
    rank: str = DEFAULT_SOLVE_RANK,
) -> dict:
    """Build an in-process MetaMetro bench with fixed Kraken 2 output and compare resolvers."""
    from metametro.bench.build import build

    work_path = Path(workdir)
    all_colourings: list[str] = []
    for cs in colouring_sets:
        for name in cs:
            if name not in all_colourings:
                all_colourings.append(str(name))
    bench_out = work_path / f"bench_{bench_name}"
    result = build(
        bench_name,
        outdir=bench_out,
        kraken_output=Path(kraken_output),
        colourings=all_colourings,
    )
    taxonomy = parse_taxdump(Path(taxdump_dir))
    report = compare_bench_against_kraken2(
        result.outdir,
        taxonomy,
        kraken_output=Path(kraken_output),
        workdir=work_path / f"compare_{bench_name}",
        resolvers=resolvers,
        colouring_sets=colouring_sets,
        rank=rank,
    )
    report["bench_name"] = bench_name
    return report


def _fmt(val: float | int | None, *, digits: int = 3, signed: bool = False) -> str:
    if val is None:
        return "—"
    if isinstance(val, int):
        return f"{val:+d}" if signed else str(val)
    return f"{val:+.{digits}f}" if signed else f"{val:.{digits}f}"


def format_markdown_table(report: dict) -> str:
    """Render a comparison report as a Markdown table plus colouring-set invariance summary."""
    lines = [
        "| Colourings | Resolver | Species hits | Species F1 | Genus hits | Genus F1 | Δ Genus F1 | Family hits | Deepest recall | Unresolved | Genus L1 | Δ Genus L1 |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for row in report["rows"]:
        m = row["metrics"]
        d = row["delta_vs_raw_kraken2"]
        is_base = row["is_baseline"]
        lines.append(
            f"| `{row['colouring_set_label']}` | `{row['resolver']}` | "
            f"{_fmt(m['species_hits'])} | {_fmt(m['species_f1'])} | "
            f"{_fmt(m['genus_hits'])} | {_fmt(m['genus_f1'])} | "
            f"{'—' if is_base else _fmt(d['genus_f1'], signed=True)} | "
            f"{_fmt(m['family_hits'])} | {_fmt(m['deepest_recall'])} | "
            f"{_fmt(m['unresolved'])} | {_fmt(m['genus_profile_l1'])} | "
            f"{'—' if is_base else _fmt(d['genus_profile_l1'], signed=True)} |"
        )
    items = list(report["stability"].values())
    stable_all = all(item["stable"] for item in items)
    all_solved = all(item.get("all_solved", False) for item in items)
    max_diff = max((item["max_profile_l1_diff"] for item in items), default=0.0)
    lines.append("")
    if not all_solved:
        status = "invariant (profiles only; no NCBI gold metrics evaluated)" if stable_all else "divergent"
    else:
        status = "invariant" if stable_all else "divergent"
    lines.append(
        f"Non-taxonomic colouring-set check across {len(report['colouring_sets'])} set(s): "
        f"{status} (max profile L1 diff: {max_diff:.6f}; `solve` currently reads only the `kraken2` namespace)."
    )
    return "\n".join(lines) + "\n"
