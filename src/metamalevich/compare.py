"""Reproducible comparison of metaMalevich resolvers against the raw Kraken 2 baseline."""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Mapping, Sequence
import csv
from pathlib import Path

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
DEFAULT_READ_BINNING_RANKS: tuple[str, ...] = ("species", "genus")

_SHORT_TO_NCBI_RANK: dict[str, str] = {
    "D": "superkingdom",
    "K": "kingdom",
    "P": "phylum",
    "C": "class",
    "O": "order",
    "F": "family",
    "G": "genus",
    "S": "species",
    "R": "no rank",
}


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


def _find_read_to_genome(bench_dir: Path) -> Path | None:
    for candidate in (
        bench_dir / "ground_truth" / "read_to_genome.tsv",
        bench_dir / "reads" / "ground_truth" / "read_to_genome.tsv",
        bench_dir / "reads" / "metadata.tsv",
    ):
        if candidate.is_file():
            return candidate
    return None


def _find_read_kraken_output(bench_dir: Path) -> Path | None:
    for candidate in (
        bench_dir / "reads" / "kraken2.output",
        bench_dir / "kraken2" / "reads.kraken",
    ):
        if candidate.is_file():
            return candidate
    return None


def _load_genome_to_taxid(bench_dir: Path) -> dict[str, int]:
    """Extract ``{genome_id: int_taxid}`` from bench ground-truth metadata when available."""
    mapping: dict[str, int] = {}
    candidates = (
        (bench_dir / "ground_truth" / "taxon_values.tsv", ("genome", "genome_id"), ("taxon", "taxid")),
        (bench_dir / "ground_truth" / "metadata.tsv", ("genome_id", "genome"), ("taxid", "taxon")),
        (bench_dir / "metadata.tsv", ("genome_id", "genome"), ("taxid", "taxon")),
    )
    for path, genome_cols, taxid_cols in candidates:
        if not path.is_file():
            continue
        with path.open("r", encoding="utf-8") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            headers = reader.fieldnames or []
            g_col = next((c for c in genome_cols if c in headers), None)
            t_col = next((c for c in taxid_cols if c in headers), None)
            if g_col is None or t_col is None:
                continue
            for row in reader:
                gid = (row.get(g_col) or "").strip()
                raw_tid = (row.get(t_col) or "").strip()
                if gid and raw_tid.isdigit() and int(raw_tid) > 0:
                    mapping[gid] = int(raw_tid)
        if mapping:
            return mapping
    return mapping


def _taxonomy_to_parents_ranks(taxonomy: Taxonomy) -> tuple[dict[int, int], dict[int, str]]:
    parents: dict[int, int] = {}
    ranks: dict[int, str] = {}
    for tid, rec in taxonomy.by_id.items():
        parents[tid] = rec.parent_taxon_id if rec.parent_taxon_id is not None else tid
        rank_text = (rec.rank or "").strip()
        ranks[tid] = _SHORT_TO_NCBI_RANK.get(rank_text, rank_text.lower() or "no rank")
    return parents, ranks


_NCBI_RANK_TO_SHORT = {
    "species": "S",
    "genus": "G",
    "family": "F",
    "order": "O",
    "class": "C",
    "phylum": "P",
    "superkingdom": "D",
}


def _find_read_metadata(bench_dir: Path) -> Path | None:
    """Locate a MetaMetro read metadata table for realized profiling truth.

    Search order: ``work/metadata.tsv`` (NCBI-pipeline benches such as
    ``phage_10``), ``reads/metadata.tsv``, ``ground_truth/read_to_genome.tsv``,
    ``reads/ground_truth/read_to_genome.tsv``.
    """
    for rel in (
        Path("work") / "metadata.tsv",
        Path("reads") / "metadata.tsv",
        Path("ground_truth") / "read_to_genome.tsv",
        Path("reads") / "ground_truth" / "read_to_genome.tsv",
    ):
        cand = bench_dir / rel
        if cand.is_file():
            return cand
    return None


def realized_truth_for_bench(
    bench_dir: Path,
    *,
    read_to_genome: Path | None = None,
    genome_to_taxid: Mapping[str, int] | None = None,
    nodes_dmp: Path | None = None,
    taxonomy: Taxonomy | None = None,
    rank: str | None = "species",
):
    """Build a ``realized`` ``ProfilingTruth`` from bench read metadata via MetaMetro 0.39.0.

    Returns ``None`` when auto-discovery finds no read metadata or no numeric
    ``genome_to_taxid`` mapping. Explicit missing ``read_to_genome`` or
    ``nodes_dmp`` raises ``FileNotFoundError`` immediately.
    """
    from metametro.bench.scoring import realized_truth_from_read_metadata
    from metametro.bench.scoring.read_binning import load_taxdump_nodes

    bench_path = Path(bench_dir)
    explicit_r2g = read_to_genome is not None
    r2g_path = Path(read_to_genome) if read_to_genome is not None else _find_read_metadata(bench_path)
    if r2g_path is None:
        return None
    if not r2g_path.is_file():
        raise FileNotFoundError(f"read_to_genome table not found: {r2g_path}")

    g2t = dict(genome_to_taxid) if genome_to_taxid is not None else _load_genome_to_taxid(bench_path)
    if not g2t:
        if explicit_r2g:
            raise ValueError(f"No numeric genome_to_taxid metadata found for {bench_path}")
        return None

    nodes_path = Path(nodes_dmp) if nodes_dmp is not None else None
    if nodes_path is not None and not nodes_path.is_file():
        raise FileNotFoundError(f"NCBI nodes.dmp not found: {nodes_path}")

    parents = ranks_map = None
    if rank is not None:
        if nodes_path is not None:
            parents, ranks_map = load_taxdump_nodes(nodes_path)
        elif taxonomy is not None:
            parents, ranks_map = _taxonomy_to_parents_ranks(taxonomy)
        else:
            raise ValueError("rank rollup requires nodes_dmp or taxonomy; pass rank=None for exact taxids")

    try:
        origin = str(r2g_path.relative_to(bench_path))
    except ValueError:
        origin = r2g_path.name
    return realized_truth_from_read_metadata(
        r2g_path,
        g2t,
        parents=parents,
        ranks=ranks_map,
        rank=rank or "",
        origin=origin,
    )


def _roll_profile_fractions(
    profile_fractions: Mapping[str, float],
    taxonomy: Taxonomy,
    rank: str,
) -> dict[int, float]:
    """Roll string-keyed ``profile_fractions`` to an NCBI rank (or exact taxids when ``rank`` is empty)."""
    short = _NCBI_RANK_TO_SHORT.get(rank) if rank else None
    out: dict[int, float] = {}
    for raw_tid, frac in profile_fractions.items():
        val = float(frac)
        if val <= 0:
            continue
        tid = int(raw_tid)
        if tid == 0 or short is None:
            target = tid
        else:
            anc = taxonomy.ancestor_at_rank(tid, short)
            target = 0 if anc is None else anc
        out[target] = out.get(target, 0.0) + val
    return out


def score_read_level_kraken2(
    bench_dir: Path,
    *,
    read_kraken_output: Path | None = None,
    read_to_genome: Path | None = None,
    genome_to_taxid: Mapping[str, int] | None = None,
    nodes_dmp: Path | None = None,
    taxonomy: Taxonomy | None = None,
    ranks: Sequence[str] = DEFAULT_READ_BINNING_RANKS,
) -> dict | None:
    """Evaluate a read-level Kraken 2 baseline via ``metametro.bench.scoring.read_binning``.

    Auto-discovery search order when explicit paths are omitted:
    - read-level Kraken 2 output: ``reads/kraken2.output``, ``kraken2/reads.kraken``;
    - read-to-genome truth table: ``ground_truth/read_to_genome.tsv``,
      ``reads/ground_truth/read_to_genome.tsv``, ``reads/metadata.tsv``;
    - numeric ``genome_to_taxid`` metadata: ``ground_truth/taxon_values.tsv``,
      ``ground_truth/metadata.tsv``, ``metadata.tsv``.

    Returns ``None`` when no read-level Kraken 2 output was passed or found in
    ``bench_dir``, or when auto-discovery finds no read-to-genome truth table or
    numeric ``genome_to_taxid`` metadata. When ``read_kraken_output`` or
    ``nodes_dmp`` is passed explicitly, missing files or conflicting truth
    entries raise immediately.
    """
    from metametro.bench.scoring.read_binning import (
        parse_kraken2_read_calls,
        score_kraken2_output,
        score_read_binning,
    )
    from metametro.errors import ContractError
    from metametro.tables import read_tsv

    bench_path = Path(bench_dir)
    explicit = read_kraken_output is not None
    kraken_path = Path(read_kraken_output) if read_kraken_output is not None else _find_read_kraken_output(bench_path)
    if kraken_path is None:
        return None
    if not kraken_path.is_file():
        raise FileNotFoundError(f"Read-level Kraken 2 output file not found: {kraken_path}")

    r2g_path = Path(read_to_genome) if read_to_genome is not None else _find_read_to_genome(bench_path)
    if r2g_path is None:
        if explicit:
            raise FileNotFoundError(f"read_to_genome.tsv not found in {bench_path}")
        return None
    if not r2g_path.is_file():
        raise FileNotFoundError(f"read_to_genome table not found: {r2g_path}")

    g2t = dict(genome_to_taxid) if genome_to_taxid is not None else _load_genome_to_taxid(bench_path)
    if not g2t:
        if explicit:
            raise ValueError(f"No numeric genome_to_taxid metadata found for {bench_path}")
        return None

    chosen_ranks = tuple(str(r) for r in ranks)
    if not chosen_ranks:
        raise ValueError("ranks must not be empty")

    nodes_path = Path(nodes_dmp) if nodes_dmp is not None else None
    if nodes_path is not None and not nodes_path.is_file():
        raise FileNotFoundError(f"NCBI nodes.dmp not found: {nodes_path}")
    rank_scores: dict[str, dict] = {}
    if nodes_path is not None:
        for eval_rank in chosen_ranks:
            score = score_kraken2_output(
                kraken_path,
                r2g_path,
                g2t,
                nodes_path,
                rank=eval_rank,
                truth_source=r2g_path.name,
            )
            rank_scores[eval_rank] = score.to_dict()
    else:
        if taxonomy is None:
            raise ValueError("Either nodes_dmp or taxonomy must be provided for read-level Kraken 2 scoring")
        parents, tax_ranks = _taxonomy_to_parents_ranks(taxonomy)
        headers, rows = read_tsv(r2g_path)
        for col in ("read_id", "genome_id"):
            if col not in headers:
                raise ValueError(f"{r2g_path} is missing required column {col!r}")
        truth_taxids: dict[str, int] = {}
        ambiguous_frags: set[str] = set()
        for row in rows:
            read_id = (row.get("read_id") or "").strip()
            if not read_id:
                continue
            frag_id = read_id[:-2] if (read_id.endswith("/1") or read_id.endswith("/2")) else read_id
            if (row.get("ambiguous") or "no").strip().lower() == "yes":
                ambiguous_frags.add(frag_id)
                continue
            gid = (row.get("genome_id") or "").strip()
            if gid not in g2t:
                raise ValueError(f"unknown genome_id {gid!r} in {r2g_path}")
            taxid = int(g2t[gid])
            prev = truth_taxids.get(frag_id)
            if prev is not None and prev != taxid:
                raise ContractError(
                    [f"conflicting truth taxids for fragment {frag_id!r} in {r2g_path}: {prev} vs {taxid}"]
                )
            truth_taxids[frag_id] = taxid
        for frag_id in ambiguous_frags:
            truth_taxids.pop(frag_id, None)
        predictions = parse_kraken2_read_calls(kraken_path)
        for eval_rank in chosen_ranks:
            score = score_read_binning(
                predictions,
                truth_taxids,
                parents,
                tax_ranks,
                rank=eval_rank,
                truth_source=r2g_path.name,
                ambiguous_skipped=len(ambiguous_frags),
            )
            rank_scores[eval_rank] = score.to_dict()

    return {
        "kraken_output": str(kraken_path),
        "read_to_genome": str(r2g_path),
        "ranks": rank_scores,
    }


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
            "genus_profile_jaccard": None,
            "exact_profile_jaccard": None,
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
        "genus_profile_jaccard": profile_genus.get("jaccard"),
        "exact_profile_jaccard": exact.get("jaccard"),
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
        "genus_profile_jaccard": _delta(metrics.get("genus_profile_jaccard"), baseline.get("genus_profile_jaccard")),
        "exact_profile_jaccard": _delta(metrics.get("exact_profile_jaccard"), baseline.get("exact_profile_jaccard")),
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
    read_kraken_output: Path | None = None,
    read_to_genome: Path | None = None,
    genome_to_taxid: Mapping[str, int] | None = None,
    nodes_dmp: Path | None = None,
    read_binning_ranks: Sequence[str] = DEFAULT_READ_BINNING_RANKS,
) -> dict:
    """Compare metaMalevich resolvers against the raw Kraken 2 column-3 baseline.

    Scores the raw Kraken 2 classified call (column 3 of ``kraken_output``) on
    the bench's unitigs using the same ``solve._gold_metrics`` scorer, then runs
    each metaMalevich resolver on every requested colouring set, computes deltas
    versus ``raw_kraken2``, and checks profile/metric invariance across
    colouring sets. Propagates bench ``libraries`` metadata via
    ``metametro.bench.bench_libraries`` and, when read-level Kraken 2 output
    and ``read_to_genome`` metadata are present, reports read-binning scores
    via ``metametro.bench.scoring.read_binning``.

    Note: ``solve._resolve_built`` currently reads only the ``kraken2``
    taxonomic colouring namespace, so invariance across colouring sets that add
    non-taxonomic layers (e.g. ``composition_kmeans``, ``decaying``) verifies by
    construction that extra layers do not perturb taxonomic resolution.
    """
    from metametro.bench import bench_libraries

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
    libraries = [lib.to_manifest_dict() for lib in bench_libraries(bench_path)]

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
    read_binning = score_read_level_kraken2(
        bench_path,
        read_kraken_output=read_kraken_output,
        read_to_genome=read_to_genome,
        genome_to_taxid=genome_to_taxid,
        nodes_dmp=nodes_dmp,
        taxonomy=taxonomy,
        ranks=read_binning_ranks,
    )

    from metametro.bench.scoring import score_profiling
    from metametro.errors import ContractError

    realized_rank = rank if rank in _NCBI_RANK_TO_SHORT else "genus"
    try:
        realized_truth = realized_truth_for_bench(
            bench_path,
            read_to_genome=read_to_genome,
            genome_to_taxid=genome_to_taxid,
            nodes_dmp=nodes_dmp,
            taxonomy=taxonomy,
            rank=realized_rank,
        )
    except ContractError:
        try:
            realized_truth = realized_truth_for_bench(
                bench_path,
                read_to_genome=read_to_genome,
                genome_to_taxid=genome_to_taxid,
                nodes_dmp=nodes_dmp,
                taxonomy=taxonomy,
                rank=None,
            )
        except ContractError as exc:
            if "missing required metadata columns" not in str(exc):
                raise
            realized_truth = None

    truth_sources: dict | None = None
    if realized_truth is not None:
        truth_sources = {
            "realized": {
                "source": realized_truth.source,
                "rank": realized_truth.rank,
                "origin": realized_truth.origin,
                "total_fragments": realized_truth.total_fragments,
                "ambiguous_skipped": realized_truth.ambiguous_skipped,
            }
        }
        for row in rows:
            pred_prof = _roll_profile_fractions(row["profile_fractions"], taxonomy, realized_truth.rank)
            row["realized_profile_scores"] = score_profiling(
                pred_prof,
                realized_truth,
                truth_source="realized",
            )

    return {
        "bench_dir": str(bench_path),
        "kraken_output": str(kraken_path),
        "baseline_resolver": RAW_KRAKEN2_LABEL,
        "rank": rank,
        "resolvers": chosen_resolvers,
        "colouring_sets": [list(cs) for cs in chosen_sets],
        "libraries": libraries,
        "truth_sources": truth_sources,
        "read_binning_baseline": read_binning,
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
    read_kraken_output: Path | None = None,
    read_to_genome: Path | None = None,
    genome_to_taxid: Mapping[str, int] | None = None,
    read_binning_ranks: Sequence[str] = DEFAULT_READ_BINNING_RANKS,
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
    taxdump_path = Path(taxdump_dir)
    taxonomy = parse_taxdump(taxdump_path)
    report = compare_bench_against_kraken2(
        result.outdir,
        taxonomy,
        kraken_output=Path(kraken_output),
        workdir=work_path / f"compare_{bench_name}",
        resolvers=resolvers,
        colouring_sets=colouring_sets,
        rank=rank,
        read_kraken_output=read_kraken_output,
        read_to_genome=read_to_genome,
        genome_to_taxid=genome_to_taxid,
        nodes_dmp=taxdump_path / "nodes.dmp",
        read_binning_ranks=read_binning_ranks,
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
        "| Colourings | Resolver | Species hits | Species F1 | Genus hits | Genus F1 | Δ Genus F1 | Family hits | Deepest recall | Unresolved | Genus L1 | Δ Genus L1 | Genus Jaccard |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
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
            f"{'—' if is_base else _fmt(d['genus_profile_l1'], signed=True)} | "
            f"{_fmt(m.get('genus_profile_jaccard'))} |"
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
    libraries = report.get("libraries") or []
    if libraries:
        lib_parts = []
        for lib in libraries:
            detail = lib.get("technology", "")
            if lib.get("layout"):
                detail = f"{detail}/{lib['layout']}"
            if lib.get("sample_id"):
                detail = f"{detail}, sample={lib['sample_id']}"
            lib_parts.append(f"`{lib['library_id']}` ({detail})")
        lines.append(f"Libraries: {', '.join(lib_parts)}.")
    read_binning = report.get("read_binning_baseline")
    if read_binning and read_binning.get("ranks"):
        lines.append("")
        lines.append("Read-level Kraken 2 baseline (`metametro.bench.scoring.read_binning`):")
        lines.append("")
        lines.append("| Rank | Total | TP | FP | FN | VP | Sensitivity | PPV | F1 | Coverage |")
        lines.append("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
        for eval_rank, score in read_binning["ranks"].items():
            lines.append(
                f"| `{eval_rank}` | {score['total']} | {score['tp']} | {score['fp']} | "
                f"{score['fn']} | {score['vp']} | "
                f"{_fmt(score['sensitivity'])} | {_fmt(score['ppv'])} | "
                f"{_fmt(score['f1'])} | {_fmt(score['coverage'])} |"
            )
    truth_sources = report.get("truth_sources") or {}
    realized_meta = truth_sources.get("realized") if isinstance(truth_sources, Mapping) else None
    if realized_meta:
        lines.append(
            f"Profiling truth source (`{realized_meta['source']}`): `{realized_meta['origin']}` "
            f"(rank `{realized_meta['rank'] or 'exact'}`, {realized_meta['total_fragments']} fragments, "
            f"{realized_meta['ambiguous_skipped']} ambiguous skipped)."
        )
    return "\n".join(lines) + "\n"
