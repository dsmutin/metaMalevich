"""Reproducible comparison of metaMalevich resolvers against the raw Kraken 2 baseline."""

from __future__ import annotations

from pathlib import Path
from typing import Sequence

from .solve import (
    DEFAULT_SOLVE_RANK,
    RESOLVERS,
    TAXONOMIC_COLOURING,
    _resolve_built,
)
from .taxonomy import Taxonomy, parse_taxdump

BASELINE_RESOLVER = "hard"
DEFAULT_COMPARE_RESOLVERS: tuple[str, ...] = (
    "hard",
    "probability_sum",
    "genus_plurality",
    "gated_neighbour",
    "path_consensus",
)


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


def compare_bench_against_kraken2(
    bench_dir: Path,
    taxonomy: Taxonomy,
    *,
    workdir: Path,
    resolvers: Sequence[str] = DEFAULT_COMPARE_RESOLVERS,
    colouring_sets: Sequence[Sequence[str]] = ((TAXONOMIC_COLOURING,),),
    rank: str = DEFAULT_SOLVE_RANK,
) -> dict:
    """Compare metaMalevich resolvers against the raw Kraken 2 (``hard``) baseline.

    Runs each resolver on every requested colouring set over a built MetaMetro
    bench directory, records classification and profiling metrics plus deltas
    versus ``hard``, and measures stability across colouring sets.
    """
    chosen_resolvers = [str(r) for r in resolvers]
    if not chosen_resolvers:
        raise ValueError("resolvers must not be empty")
    unknown_resolvers = [r for r in chosen_resolvers if r not in RESOLVERS]
    if unknown_resolvers:
        raise ValueError(f"unknown resolver(s): {', '.join(unknown_resolvers)}")
    if BASELINE_RESOLVER not in chosen_resolvers:
        raise ValueError(f"resolvers must include the raw Kraken 2 baseline {BASELINE_RESOLVER!r}")

    chosen_sets = [tuple(str(c) for c in cs) for cs in colouring_sets]
    if not chosen_sets:
        raise ValueError("colouring_sets must not be empty")
    for cs in chosen_sets:
        if not cs or TAXONOMIC_COLOURING not in cs:
            raise ValueError(f"each colouring set must include {TAXONOMIC_COLOURING!r}; got {list(cs)!r}")

    bench_path = Path(bench_dir)
    work_path = Path(workdir)
    rows: list[dict] = []

    for set_idx, cs in enumerate(chosen_sets):
        set_label = "+".join(cs)
        set_rows: list[dict] = []
        baseline_flat: dict[str, float | int | None] | None = None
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
                "is_baseline": resolver == BASELINE_RESOLVER,
                "solved": bool(solved["solved"]),
                "n_unitigs": int(solved["n_unitigs"]),
                "n_coloured_unitigs": int(solved["n_coloured_unitigs"]),
                "colourings_used": solved["colourings_used"],
                "profile_fractions": dict(solved["profile_fractions"]),
                "metrics": flat,
            }
            if solved.get("metrics") is None:
                entry["metrics_reason"] = solved.get("metrics_reason")
            if resolver == BASELINE_RESOLVER:
                baseline_flat = flat
            set_rows.append(entry)

        assert baseline_flat is not None
        for entry in set_rows:
            m = entry["metrics"]
            entry["delta_vs_hard"] = {
                "species_hits": _delta(m["species_hits"], baseline_flat["species_hits"]),
                "species_f1": _delta(m["species_f1"], baseline_flat["species_f1"]),
                "genus_hits": _delta(m["genus_hits"], baseline_flat["genus_hits"]),
                "genus_f1": _delta(m["genus_f1"], baseline_flat["genus_f1"]),
                "family_hits": _delta(m["family_hits"], baseline_flat["family_hits"]),
                "deepest_recall": _delta(m["deepest_recall"], baseline_flat["deepest_recall"]),
                "unresolved": _delta(m["unresolved"], baseline_flat["unresolved"]),
                "genus_profile_l1": _delta(m["genus_profile_l1"], baseline_flat["genus_profile_l1"]),
                "exact_profile_l1": _delta(m["exact_profile_l1"], baseline_flat["exact_profile_l1"]),
            }
            rows.append(entry)

    stability: dict[str, dict] = {}
    for resolver in chosen_resolvers:
        r_rows = [row for row in rows if row["resolver"] == resolver]
        ref_profile = r_rows[0]["profile_fractions"]
        ref_metrics = r_rows[0]["metrics"]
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
            "stable": metrics_match and max_l1 <= 1e-9,
            "max_profile_l1_diff": max_l1,
        }

    return {
        "bench_dir": str(bench_path),
        "baseline_resolver": BASELINE_RESOLVER,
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
    """Render a comparison report as a Markdown table plus colouring-set stability summary."""
    lines = [
        "| Colourings | Resolver | Species hits | Species F1 | Genus hits | Genus F1 | Δ Genus F1 | Family hits | Deepest recall | Unresolved | Genus L1 | Δ Genus L1 |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for row in report["rows"]:
        m = row["metrics"]
        d = row["delta_vs_hard"]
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
    stable_all = all(item["stable"] for item in report["stability"].values())
    max_diff = max((item["max_profile_l1_diff"] for item in report["stability"].values()), default=0.0)
    lines.append("")
    lines.append(
        f"Colouring-set stability across {len(report['colouring_sets'])} set(s): "
        f"{'stable' if stable_all else 'divergent'} (max profile L1 diff: {max_diff:.6f})."
    )
    return "\n".join(lines) + "\n"
