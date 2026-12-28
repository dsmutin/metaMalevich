"""Run colouring and resolution hypotheses on a closed community.

The k-mer graph is rebuilt from contig sequences with the ``top_k`` and
``min_sim`` recorded in ``graph/graph_meta.txt``. The original edge list was
not in the bundle, so edge ids here are new and are not joined to
``strategy_b`` rows.
"""

from __future__ import annotations

from metamalevich.colourings_used import describe_taxon_palette
from metamalevich.composition_genus import composition_genus_graph

import math

import hashlib

from pathlib import Path

import yaml

from metamalevich import __version__
from metamalevich.aggregate import aggregate, normalize, roll_counts
from metamalevich.bridge import export_tocumg
from metamalevich.evaluate import abundance_scores, classification_scores, neighbour_agreement
from metamalevich.evidence import colours_from_weights, make_layer
from metamalevich.evidence import EvidenceGraph
from metamalevich.confident_lock import confident_lock
from metamalevich.edge_cut import cut_then_leak
from metamalevich.flip import infer_on_flipped_graph
from metamalevich.genus_plurality import genus_plurality
from metamalevich.label_drop import drop_unsupported_labels, false_positive_report, logistic_label_drop
from metamalevich.leakage import decaying_leakage
from metamalevich.margin_mixture import margin_mixture
from metamalevich.unanimous_rescue import unanimous_rescue
from metamalevich.native import DEFAULT_MAX_NODES, kmer_graph, kraken_counts, tool_source
from metamalevich.plots import write_abundance_chart, write_summary_charts
from metamalevich.read_map import map_reads_minimap2
from metamalevich.reprofile import profile_nodes
from metamalevich.resolve import edge_distributions, hard_assignment, resolve, resolver_parameters
from metamalevich.tables import read_csv, read_fasta, read_tsv, write_tsv
from metamalevich.taxonomy import Taxonomy, parse_kraken_report

DATASETS = {
    "samovar10": {
        "fasta": "samovar10/assembly/assembly.fasta",
        "kraken": "samovar10/kraken2/whole_contig.output",
        "report": "samovar10/kraken2/whole_contig.report",
        "truth": "samovar10/ground_truth/ground_truth.csv",
        "abundance": "samovar10/ground_truth/genome_to_taxonomy.csv",
        "reads_manifest": "samovar10/reads/simulation_manifest.tsv",
        "reads_dir": "samovar10/reads",
        "top_k": 8,
        "min_sim": 0.15,
        "graph_note": "samovar10/graph/graph_meta.txt records top_k=8 and min_sim=0.15",
    },
}

INPUT_GRAPH = "canonical 4-mer cosine kNN rebuilt from assembly contigs"
GRAPH_CONSTRUCTION_METHOD = "symmetrized top-k cosine on canonical 4-mer frequencies"

ABUNDANCE_CHART_HYPOTHESES = (
    "initial_colouring",
    "probability_sum",
    "gated_neighbour",
    "bayesian_edge",
    "edge_union",
    "leakage",
    "leakage_flipped",
    "label_drop",
    "logistic_drop",
    "confident_lock",
    "unanimous_rescue",
    "cut_then_leak",
    "genus_plurality",
    "margin_mixture",
    "coverage_weighted",
    # Species scatterplots exclude genus-only estimates.
)

HYPOTHESES = (
    "initial_colouring",
    "probability_sum",
    "lca",
    "gated_neighbour",
    "bayesian_edge",
    "edge_union",
    "leakage",
    "leakage_flipped",
    "label_drop",
    "label_drop_flipped",
    "logistic_drop",
    "logistic_drop_flipped",
    "confident_lock",
    "unanimous_rescue",
    "cut_then_leak",
    "genus_plurality",
    "margin_mixture",
    "coverage_weighted",
    "composition_genus",
)

# Parameters recorded in each hypothesis manifest. Graph-free methods keep
# the values from ``resolver_parameters``.
HYPOTHESIS_PARAMETERS = {
    "edge_union": {"graph": "line", "edge_taxon": "sum of the two endpoint distributions"},
    "leakage": {"graph": "contig", "decay": 0.5, "iterations": 4},
    "leakage_flipped": {"graph": "line", "decay": 0.5, "iterations": 4},
    "label_drop": {"graph": "contig", "min_own": 0.05, "min_neighbour": 0.05},
    "label_drop_flipped": {"graph": "line", "min_own": 0.05, "min_neighbour": 0.05},
    "logistic_drop": {
        "graph": "contig",
        "fit": "pseudo-label neighbour agreement",
        "iterations": 200,
        "step": 0.5,
        "l2": 1.0,
        "threshold": 0.5,
    },
    "logistic_drop_flipped": {
        "graph": "line",
        "fit": "pseudo-label neighbour agreement",
        "iterations": 200,
        "step": 0.5,
        "l2": 1.0,
        "threshold": 0.5,
    },
    "confident_lock": {"graph": "contig", "confident": 0.8, "vote_min": 0.75, "genus": "same"},
    "unanimous_rescue": {"graph": "contig", "uncertain": 0.55, "mix": 0.5},
    "cut_then_leak": {"graph": "contig", "confident": 0.8, "decay": 0.5, "iterations": 4},
    "genus_plurality": {"graph": False, "confident": 0.9, "uncertain": 0.5, "prior": "genus plurality"},
    "margin_mixture": {"graph": False, "margin": 0.4, "argmax": "preserved"},
    "coverage_weighted": {
        "graph": False,
        "abundance_weight": "node_length * coverage",
        "coverage_source": "node_reads / node_length (0.0 for uncovered contigs when reads map; node_length fallback when all zero)",
    },
    "composition_genus": {"graph": False, "k": 4, "min_sim": 0.0, "rank": "G", "donor": "nearest genus-labelled 4-mer"},
}

PROFILE_COLUMNS = [
    "taxon_id",
    "rank",
    "name",
    "estimated_abundance",
    "relative_abundance",
    "assigned_bases",
    "assigned_reads",
    "unique_bases",
    "shared_bases",
    "ambiguous_bases",
    "confidence",
    "abundance_ci_low",
    "abundance_ci_high",
    "relative_abundance_ci_low",
    "relative_abundance_ci_high",
]


def cache_signature(payload: dict) -> str:
    """Stable sidecar text for one cached table."""
    return yaml.safe_dump(payload, sort_keys=True)


def cache_is_fresh(path: Path, signature: str) -> bool:
    """True when ``path`` exists and its sidecar still matches ``signature``."""
    meta = Path(str(path) + ".meta")
    if not path.is_file() or not meta.is_file():
        return False
    return meta.read_text(encoding="utf-8") == signature


def write_cache_signature(path: Path, signature: str) -> None:
    """Record the inputs that produced ``path``."""
    Path(str(path) + ".meta").write_text(signature, encoding="utf-8")


def _file_sha256(path: Path) -> str:
    """Return the hex SHA-256 digest of ``path``."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(1 << 20):
            digest.update(chunk)
    return digest.hexdigest()


def kraken_cache_signature(kraken: Path, fasta: Path) -> str:
    """Cache key for ``kraken_counts.tsv``, keyed on both Kraken and FASTA contents."""
    return cache_signature(
        {
            "tool": "kraken_count",
            "source_mtime_ns": tool_source("kraken_count").stat().st_mtime_ns,
            "input_size": kraken.stat().st_size,
            "input_mtime_ns": kraken.stat().st_mtime_ns,
            "input_sha256": _file_sha256(kraken),
            "fasta_size": fasta.stat().st_size,
            "fasta_sha256": _file_sha256(fasta),
        }
    )


def graph_cache_signature(
    fasta: Path,
    *,
    top_k: int,
    min_sim: float,
    max_nodes: int,
) -> str:
    """Cache key for ``knn_edges.tsv``, keyed on FASTA content and graph parameters."""
    return cache_signature(
        {
            "tool": "kmer_knn",
            "source_mtime_ns": tool_source("kmer_knn").stat().st_mtime_ns,
            "fasta_size": fasta.stat().st_size,
            "fasta_mtime_ns": fasta.stat().st_mtime_ns,
            "fasta_sha256": _file_sha256(fasta),
            "top_k": int(top_k),
            "min_sim": float(min_sim),
            "max_nodes": int(max_nodes),
        }
    )


def _group_counts(rows: list[dict[str, str]]) -> dict[str, dict[int, float]]:
    grouped: dict[str, dict[int, float]] = {}
    for row in rows:
        seq_id = row["seq_id"]
        taxon_id = int(row["taxon_id"])
        table = grouped.setdefault(seq_id, {})
        table[taxon_id] = table.get(taxon_id, 0.0) + float(row["count"])
    return grouped


def species_abundance(rows: list[dict[str, str]], taxonomy: Taxonomy) -> dict[int, float]:
    """Sum genome abundances after rolling each taxon id to species."""
    abundance: dict[int, float] = {}
    for row in rows:
        taxon_id = _species_truth(taxonomy, int(row["taxon_id"]))
        abundance[taxon_id] = abundance.get(taxon_id, 0.0) + float(row["genome_abundance"])
    return abundance


def read_manifest_abundance(rows: list[dict[str, str]], taxonomy: Taxonomy) -> dict[int, float]:
    """Build relative species abundance from per-read taxon ids in a simulation manifest."""
    if not rows:
        raise ValueError("simulation manifest contains no read rows")
    weights: dict[int, float] = {}
    has_len_flags: set[bool] = set()
    for row in rows:
        raw_taxon = row.get("taxon_id") or row.get("taxid") or row.get("species_taxid")
        if raw_taxon is None or str(raw_taxon).strip() == "":
            raise ValueError("simulation manifest row is missing a taxon_id column")
        taxon_id = _species_truth(taxonomy, int(raw_taxon))
        raw_len = row.get("read_length")
        if raw_len in (None, ""):
            raw_len = row.get("length")
        has_len = raw_len not in (None, "")
        has_len_flags.add(has_len)
        weight = float(raw_len) if has_len else 1.0
        if not math.isfinite(weight) or weight < 0:
            raise ValueError(f"simulation manifest read weight must be finite and non-negative, got {weight}")
        weights[taxon_id] = weights.get(taxon_id, 0.0) + weight
    if len(has_len_flags) > 1:
        raise ValueError("simulation manifest mixes rows with and without read_length/length")
    total = sum(weights.values())
    if total <= 0:
        raise ValueError("simulation manifest total read weight must be positive")
    return {taxon_id: value / total for taxon_id, value in weights.items()}


def _genome_taxon_map(rows: list[dict[str, str]]) -> dict[str, int]:
    """Map simulation genome ids to taxon ids from ``genome_to_taxonomy.csv``."""
    mapping: dict[str, int] = {}
    for row in rows:
        genome_id = str(row.get("genome_id") or "").strip()
        raw_taxon = str(row.get("taxon_id") or "").strip()
        if not genome_id or not raw_taxon:
            raise ValueError("genome_to_taxonomy.csv needs genome_id and taxon_id")
        mapping[genome_id] = int(raw_taxon)
    if not mapping:
        raise ValueError("genome_to_taxonomy.csv contains no genome rows")
    return mapping


def abundance_from_genome_reads(
    manifest_path: Path,
    rows: list[dict[str, str]],
    genome_to_taxon: dict[str, int],
    taxonomy: Taxonomy,
) -> dict[int, float]:
    """Relative species abundance from the simulated reads of each origin genome.

    ``simulation_manifest.tsv`` on samovar10 has one row per genome
    (``genome_id``, ``read_file``), not one row per read. Each read in that
    genome's FASTQ keeps the pre-generation taxon of the genome. Abundance is
    the share of sequenced bases.
    """
    from metamalevich.read_map import read_fastq

    if not rows:
        raise ValueError("simulation manifest contains no genome rows")
    weights: dict[int, float] = {}
    reads_dir = manifest_path.parent
    for row in rows:
        genome_id = str(row.get("genome_id") or "").strip()
        read_file = str(row.get("read_file") or "").strip()
        if not genome_id or not read_file:
            raise ValueError("simulation manifest genome row needs genome_id and read_file")
        if str(row.get("exists") or "True").strip().lower() in {"0", "false", "no"}:
            raise ValueError(f"simulation manifest marks {read_file} as missing")
        if genome_id not in genome_to_taxon:
            raise ValueError(f"genome {genome_id} has no taxon id in genome_to_taxonomy.csv")
        path = reads_dir / read_file
        if not path.is_file() or path.stat().st_size == 0:
            raise ValueError(f"simulated reads are missing or empty: {path}")
        bases = 0
        n_reads = 0
        for _read_id, sequence in read_fastq(path):
            n_reads += 1
            bases += len(sequence)
        if n_reads == 0 or bases <= 0:
            raise ValueError(f"{path}: FASTQ contains no reads")
        taxon_id = _species_truth(taxonomy, genome_to_taxon[genome_id])
        weights[taxon_id] = weights.get(taxon_id, 0.0) + bases
    total = sum(weights.values())
    if total <= 0:
        raise ValueError("simulation manifest total read bases must be positive")
    return {taxon_id: value / total for taxon_id, value in weights.items()}


def load_truth_abundance(
    data_root: Path,
    spec: dict,
    taxonomy: Taxonomy,
) -> tuple[dict[int, float], dict[str, str]]:
    """Load the dataset truth abundance profile and record its source.

    A per-read manifest with ``taxon_id`` is used when that column is present.
    The samovar10 manifest lists one FASTQ per origin genome; those reads are
    counted by base and mapped through ``genome_to_taxonomy.csv``. When the
    manifest is absent, abundance falls back to ``genome_to_taxonomy.csv``.
    """
    manifest_rel = spec.get("reads_manifest")
    if manifest_rel:
        manifest_path = data_root / manifest_rel
        if manifest_path.exists():
            rows = read_tsv(manifest_path)
            if not rows:
                raise ValueError(f"{manifest_path}: simulation manifest contains no rows")
            if any(str(row.get("taxon_id") or row.get("taxid") or row.get("species_taxid") or "").strip() for row in rows):
                return (
                    read_manifest_abundance(rows, taxonomy),
                    {
                        "truth_abundance_source": str(manifest_rel),
                        "truth_abundance_kind": "per_read_taxon_id",
                        "truth_source": "realized",
                    },
                )
            if "genome_id" in rows[0] and "read_file" in rows[0]:
                genome_rows = read_csv(data_root / spec["abundance"])
                return (
                    abundance_from_genome_reads(
                        manifest_path, rows, _genome_taxon_map(genome_rows), taxonomy
                    ),
                    {
                        "truth_abundance_source": str(manifest_rel),
                        "truth_abundance_kind": "per_genome_fastq_bases",
                        "truth_source": "realized",
                    },
                )
            raise ValueError(
                f"{manifest_path}: simulation manifest needs taxon_id, or genome_id and read_file"
            )
    abundance_rel = spec["abundance"]
    return (
        species_abundance(read_csv(data_root / abundance_rel), taxonomy),
        {
            "truth_abundance_source": str(abundance_rel),
            "truth_abundance_kind": "genome_abundance",
            "truth_source": "requested",
        },
    )


def _species_truth(taxonomy: Taxonomy, taxon_id: int) -> int:
    rolled = taxonomy.ancestor_at_rank(taxon_id, "S")
    return taxon_id if rolled is None else rolled


def _one_hot_call(call: int, taxonomy: Taxonomy) -> dict[int, float]:
    if call == 0:
        return {0: 1.0}
    species = taxonomy.ancestor_at_rank(call, "S")
    return {0 if species is None else species: 1.0}


def graph_variants(
    evidence: dict[str, dict[int, float]],
    edges: list[dict],
) -> dict[str, dict[str, dict[int, float]]]:
    """Infer the line-graph, leakage, and label-drop hypotheses.

    ``edge_union`` colours each edge with every taxon on either endpoint and
    projects that mass back onto the contigs. Leakage and both label drops
    run once on the contig graph and once on the line graph. The logistic
    drop fits pseudo-labels on the graph it filters. It does not see the
    ground truth.
    """

    def _as_is(distributions: dict[str, dict[int, float]], _edges: list[dict]) -> dict[str, dict[int, float]]:
        return {node_id: dict(weights) for node_id, weights in distributions.items()}

    def _leak(distributions: dict[str, dict[int, float]], graph: list[dict]) -> dict[str, dict[int, float]]:
        return decaying_leakage(distributions, graph)

    def _drop(distributions: dict[str, dict[int, float]], graph: list[dict]) -> dict[str, dict[int, float]]:
        return drop_unsupported_labels(distributions, graph)

    def _logistic(distributions: dict[str, dict[int, float]], graph: list[dict]) -> dict[str, dict[int, float]]:
        return logistic_label_drop(distributions, graph)

    return {
        "edge_union": infer_on_flipped_graph(edges, evidence, _as_is),
        "leakage": decaying_leakage(evidence, edges),
        "leakage_flipped": infer_on_flipped_graph(edges, evidence, _leak),
        "label_drop": drop_unsupported_labels(evidence, edges),
        "label_drop_flipped": infer_on_flipped_graph(edges, evidence, _drop),
        "logistic_drop": logistic_label_drop(evidence, edges),
        "logistic_drop_flipped": infer_on_flipped_graph(edges, evidence, _logistic),
    }


def decision_variants(
    evidence: dict[str, dict[int, float]],
    edges: list[dict],
    taxonomy: Taxonomy,
    calls: dict[str, int],
    lengths: dict[str, int],
) -> dict[str, dict[str, dict[int, float]]]:
    """Infer the five resolvers chosen from the node, edge, and taxon error split.

    Confident calls stay locked. An uncertain node takes a neighbour only when
    every neighbour agrees. Leakage runs after confident disagreements are cut.
    The genus prior and the close same-genus mixture do not use edges.
    """
    return {
        "confident_lock": confident_lock(evidence, edges, taxonomy),
        "unanimous_rescue": unanimous_rescue(evidence, edges, taxonomy),
        "cut_then_leak": cut_then_leak(evidence, edges, taxonomy),
        "genus_plurality": genus_plurality(evidence, edges, taxonomy, calls, lengths),
        "margin_mixture": margin_mixture(evidence, edges, taxonomy),
    }


def _lca_distribution(counts: dict[int, float], taxonomy: Taxonomy) -> dict[int, float]:
    weights = aggregate(counts, "lca", taxonomy, min_fraction=0.05)
    if not weights:
        return {0: 1.0}
    taxon_id = next(iter(weights))
    if taxon_id == 0:
        return {0: 1.0}
    species = taxonomy.ancestor_at_rank(taxon_id, "S")
    return {0 if species is None else species: 1.0}


def _evidence_distributions(
    counts: dict[str, dict[int, float]],
    taxonomy: Taxonomy,
    calls: dict[str, int],
) -> dict[str, dict[int, float]]:
    """Species-level k-mer distributions and the raw counts behind them.

    K-mers placed above species, including unclassified, are not spread across
    child species. A node with no species-level k-mers keeps the Kraken call
    when that call itself rolls to species. The second map holds the un-normalized
    species counts, which stay empty for that call fallback.
    """
    distributions = {}
    raw_counts: dict[str, dict[int, float]] = {}
    for node_id in set(counts) | set(calls):
        rolled = roll_counts(counts.get(node_id, {}), taxonomy, "S")
        rolled.pop(0, None)
        if rolled:
            raw_counts[node_id] = rolled
            distributions[node_id] = normalize(rolled)
        else:
            raw_counts[node_id] = {}
            distributions[node_id] = _one_hot_call(calls.get(node_id, 0), taxonomy)
    return distributions, raw_counts


def require_consistent_ids(
    *,
    dataset: str,
    sequences: set[str],
    calls: set[str],
    truth: set[str],
    lengths: set[str],
) -> None:
    """Fail when contig ids disagree across FASTA, Kraken calls, truth, and lengths."""
    problems = []
    if sequences != calls:
        problems.append(f"fasta/kraken symmetric difference {sorted(sequences ^ calls)[:8]}")
    if sequences != truth:
        problems.append(f"fasta/truth symmetric difference {sorted(sequences ^ truth)[:8]}")
    if sequences != lengths:
        problems.append(f"fasta/lengths symmetric difference {sorted(sequences ^ lengths)[:8]}")
    if not sequences:
        problems.append("FASTA has no sequences")
    if problems:
        raise ValueError(f"{dataset}: contig ids do not match: " + "; ".join(problems))


def _load_edges(path: Path) -> list[dict]:
    edges = []
    for row in read_tsv(path):
        edges.append(
            {
                "edge_id": row["edge_id"],
                "source": row["source"],
                "target": row["target"],
                "orientation": row.get("orientation") or "++",
                "weight": float(row["weight"]),
            }
        )
    return edges


def _relative_from_profile(rows: list[dict], unclassified_fraction: float) -> dict[int, float]:
    predicted = {int(row["taxon_id"]): float(row["relative_abundance"]) for row in rows}
    if unclassified_fraction > 0:
        predicted[0] = predicted.get(0, 0.0) + unclassified_fraction
    return predicted


def run_dataset(
    data_root: Path,
    name: str,
    *,
    intermediate: Path,
    benchmark: Path,
    max_nodes: int = DEFAULT_MAX_NODES,
) -> list[dict]:
    """Colour one dataset, resolve it, and write one folder per hypothesis."""
    spec = DATASETS[name]
    fasta = data_root / spec["fasta"]
    for label, path in (
        ("assembly", fasta),
        ("kraken", data_root / spec["kraken"]),
        ("report", data_root / spec["report"]),
        ("truth", data_root / spec["truth"]),
        ("abundance", data_root / spec["abundance"]),
    ):
        if not path.is_file() or path.stat().st_size == 0:
            raise FileNotFoundError(f"{name}: missing or empty {label} file: {path}")
    kraken = data_root / spec["kraken"]
    report_path = data_root / spec["report"]
    work = intermediate / name
    work.mkdir(parents=True, exist_ok=True)
    counts_path = work / "kraken_counts.tsv"
    calls_path = work / "kraken_calls.tsv"
    edges_path = work / "knn_edges.tsv"
    kraken_signature = kraken_cache_signature(kraken, fasta)
    if not (cache_is_fresh(counts_path, kraken_signature) and calls_path.is_file()):
        kraken_counts(kraken, counts_path, calls_path)
        write_cache_signature(counts_path, kraken_signature)
    graph_signature = graph_cache_signature(
        fasta,
        top_k=int(spec["top_k"]),
        min_sim=float(spec["min_sim"]),
        max_nodes=int(max_nodes),
    )
    lengths_path = Path(str(edges_path) + ".lengths.tsv")
    if not (cache_is_fresh(edges_path, graph_signature) and lengths_path.is_file()):
        kmer_graph(
            fasta,
            edges_path,
            top_k=int(spec["top_k"]),
            min_sim=float(spec["min_sim"]),
            max_nodes=int(max_nodes),
        )
        write_cache_signature(edges_path, graph_signature)
    taxonomy = parse_kraken_report(
        report_path.read_text(encoding="utf-8"),
        source="kraken2",
        version=spec["report"],
    )
    counts = _group_counts(read_tsv(counts_path))
    calls = {row["seq_id"]: int(row["taxon_id"]) for row in read_tsv(calls_path)}
    edges = _load_edges(edges_path)
    lengths = {row["node_id"]: int(row["length"]) for row in read_tsv(Path(str(edges_path) + ".lengths.tsv"))}
    sequences = {node_id: sequence for node_id, sequence in read_fasta(fasta)}
    if lengths != {key: len(seq) for key, seq in sequences.items()} or not all(lengths.values()):
        raise ValueError(f"{name}: cached lengths must match non-empty FASTA sequences")

    evidence, raw_counts = _evidence_distributions(counts, taxonomy, calls)
    calls_dist = {node_id: _one_hot_call(calls.get(node_id, 0), taxonomy) for node_id in evidence}
    lca_dist = {node_id: _lca_distribution(counts.get(node_id, {}), taxonomy) for node_id in evidence}
    edge_dist = edge_distributions(edges, evidence)
    graph_methods = {
        "gated_neighbour": resolve(evidence, edges, "gated_neighbour", edge_dist),
        "bayesian_edge": resolve(evidence, edges, "bayesian_edge", edge_dist),
        **graph_variants(evidence, edges),
        **decision_variants(evidence, edges, taxonomy, calls, lengths),
    }
    genus_labels = {
        node_id: (taxonomy.ancestor_at_rank(next(iter(dist)), "G") or 0) if dist else 0
        for node_id, dist in calls_dist.items()
    }
    comp_labels = composition_genus_graph(sequences, genus_labels, min_sim=0.0)
    comp_dist = {
        node_id: ({taxon_id: 1.0} if taxon_id > 0 else {})
        for node_id, taxon_id in comp_labels.items()
    }
    resolved = {
        "initial_colouring": hard_assignment(calls_dist),
        "probability_sum": evidence,
        "lca": lca_dist,
        "coverage_weighted": evidence,
        "composition_genus": comp_dist,
        **graph_methods,
    }
    _write_evidence_tables(work, evidence, raw_counts, edge_dist, taxonomy)
    node_taxa = {node_id: [taxon_id for taxon_id in dist if taxon_id != 0] for node_id, dist in evidence.items()}
    edge_taxa = {edge_id: [taxon_id for taxon_id in dist if taxon_id != 0] for edge_id, dist in edge_dist.items()}
    tocumg = export_tocumg(
        graph_id=name,
        sequences=sequences,
        edges=edges,
        node_taxa=node_taxa,
        edge_taxa=edge_taxa,
        taxonomy_names={taxon_id: taxonomy.name(taxon_id) for taxon_id in taxonomy.by_id},
        destination=work / "tocumg",
        relative_to=Path.cwd(),
    )
    _store_colour_layer(work, taxonomy, spec)
    reads_dir = data_root / spec["reads_dir"]
    manifest_path = data_root / spec["reads_manifest"]
    if not manifest_path.is_file() or manifest_path.stat().st_size == 0:
        raise FileNotFoundError(f"{name}: missing or empty reads manifest: {manifest_path}")
    listed = [row.get("read_file", "").strip() for row in read_tsv(manifest_path)]
    if not listed or any(not item for item in listed):
        raise ValueError(f"{name}: reads manifest has no read_file column values: {manifest_path}")
    if len(listed) != len(set(listed)):
        raise ValueError(f"{name}: reads manifest lists a FASTQ more than once: {manifest_path}")
    read_files = []
    missing_reads = []
    for item in listed:
        path = reads_dir / item
        if not path.is_file() or path.stat().st_size == 0:
            missing_reads.append(str(path))
        else:
            read_files.append(path)
    if missing_reads:
        raise FileNotFoundError(f"{name}: missing read files: {', '.join(missing_reads)}")
    node_reads, unmapped_reads = map_reads_minimap2(fasta, read_files)
    has_mapped_reads = node_reads is not None and any(
        float(node_reads.get(node_id, 0.0)) > 0.0 for node_id in lengths
    )
    node_coverage: dict[str, float] | None = (
        {
            node_id: (
                float(node_reads.get(node_id, 0.0)) / lengths[node_id]
                if lengths[node_id] > 0
                else 0.0
            )
            for node_id in lengths
        }
        if has_mapped_reads and node_reads is not None
        else None
    )

    # Predictions are fixed before loading the evaluation labels.
    truth_rows = read_csv(data_root / spec["truth"])
    node_truth = {}
    for row in truth_rows:
        node_truth[row["contig_id"]] = _species_truth(taxonomy, int(row["taxon_id"]))
    require_consistent_ids(
        dataset=name,
        sequences=set(sequences),
        calls=set(calls),
        truth=set(node_truth),
        lengths=set(lengths),
    )
    truth_abundance, truth_abundance_meta = load_truth_abundance(data_root, spec, taxonomy)

    metric_rows = []
    for hypothesis in HYPOTHESES:
        metric_rows.append(
            _write_hypothesis(
                hypothesis=hypothesis,
                dataset=name,
                distributions=resolved[hypothesis],
                lengths=lengths,
                taxonomy=taxonomy,
                edges=edges,
                node_truth=node_truth,
                truth_abundance=truth_abundance,
                truth_abundance_meta=truth_abundance_meta,
                benchmark=benchmark,
                spec=spec,
                tocumg=tocumg,
                report_path=report_path,
                node_reads=node_reads,
                unmapped_reads=unmapped_reads,
                node_coverage=node_coverage if hypothesis == "coverage_weighted" else None,
            )
        )
    return metric_rows


def _store_colour_layer(work: Path, taxonomy: Taxonomy, spec: dict) -> None:
    layer = make_layer(
        layer_id="tca-kmer-probability-sum",
        source="kraken2",
        method="probability_sum",
        database="kraken2",
        database_version=taxonomy.version,
        parameters={"aggregation": "probability_sum", "rank": "S", "top_k": spec["top_k"], "min_sim": spec["min_sim"]},
        taxonomy_version=taxonomy.version,
        operation="replace",
    )
    payload = {
        "layer_id": layer.layer_id,
        "source": layer.source,
        "method": layer.method,
        "database": layer.database,
        "database_version": layer.database_version,
        "parameters": layer.parameters,
        "taxonomy_version": layer.taxonomy_version,
        "timestamp": layer.timestamp,
        "operation": layer.operation,
    }
    (work / "colour_layer.yaml").write_text(yaml.safe_dump(payload, sort_keys=False), encoding="utf-8")


def _write_evidence_tables(
    work: Path,
    evidence: dict[str, dict[int, float]],
    raw_counts: dict[str, dict[int, float]],
    edge_dist: dict[str, dict[int, float]],
    taxonomy: Taxonomy,
) -> None:
    graph = EvidenceGraph()
    incoming = {}
    for node_id, weights in evidence.items():
        incoming[node_id] = colours_from_weights(
            weights,
            evidence_type="kmer",
            source="kraken2",
            counts=raw_counts.get(node_id, {}),
        )
    graph.apply(
        "node",
        incoming,
        make_layer(
            layer_id="observed-nodes",
            source="kraken2",
            method="probability_sum",
            database="kraken2",
            database_version=taxonomy.version,
            parameters={"rank": "S"},
            taxonomy_version=taxonomy.version,
            operation="replace",
        ),
    )
    edge_incoming = {}
    for edge_id, weights in edge_dist.items():
        edge_incoming[edge_id] = colours_from_weights(
            weights,
            evidence_type="shared_kmer_mass",
            source="endpoint_min",
        )
    graph.apply(
        "edge",
        edge_incoming,
        make_layer(
            layer_id="observed-edges",
            source="endpoint_min",
            method="probability_sum",
            database="kraken2",
            database_version=taxonomy.version,
            parameters={"edge_colour": "min_endpoint_mass"},
            taxonomy_version=taxonomy.version,
            operation="replace",
        ),
    )
    node_rows = []
    for node_id, colours in sorted(graph.node_colours.items()):
        for colour in colours:
            node_rows.append(
                {
                    "node_id": node_id,
                    "taxon_id": colour.taxon_id,
                    "weight": f"{colour.weight:.6f}",
                    "evidence_count": f"{colour.evidence_count:.6f}",
                    "rank": taxonomy.rank(colour.taxon_id),
                }
            )
    edge_rows = []
    for edge_id, colours in sorted(graph.edge_colours.items()):
        for colour in colours:
            edge_rows.append(
                {
                    "edge_id": edge_id,
                    "taxon_id": colour.taxon_id,
                    "weight": f"{colour.weight:.6f}",
                    "evidence_count": f"{colour.evidence_count:.6f}",
                }
            )
    write_tsv(work / "node_evidence.tsv", node_rows, ["node_id", "taxon_id", "weight", "evidence_count", "rank"])
    write_tsv(work / "edge_evidence.tsv", edge_rows, ["edge_id", "taxon_id", "weight", "evidence_count"])


def _write_hypothesis(
    *,
    hypothesis: str,
    dataset: str,
    distributions: dict[str, dict[int, float]],
    lengths: dict[str, int],
    taxonomy: Taxonomy,
    edges: list[dict],
    node_truth: dict[str, int],
    truth_abundance: dict[int, float],
    truth_abundance_meta: dict[str, str] | None = None,
    benchmark: Path,
    spec: dict,
    tocumg: dict,
    report_path: Path,
    node_reads: dict[str, float] | None = None,
    unmapped_reads: float = 0.0,
    node_coverage: dict[str, float] | None = None,
) -> dict:
    rows, summary = profile_nodes(
        distributions,
        lengths,
        taxonomy,
        node_reads=node_reads,
        unmapped_reads=unmapped_reads,
        node_coverage=node_coverage,
    )
    eval_rank = "G" if hypothesis == "composition_genus" else "S"
    if eval_rank == "G":
        eval_node_truth = {
            node_id: (taxonomy.ancestor_at_rank(tid, "G") or 0) for node_id, tid in node_truth.items()
        }
        eval_truth_abundance: dict[int, float] = {}
        for tid, share in truth_abundance.items():
            gtid = taxonomy.ancestor_at_rank(tid, "G")
            if gtid is not None:
                eval_truth_abundance[gtid] = eval_truth_abundance.get(gtid, 0.0) + share
    else:
        eval_node_truth = node_truth
        eval_truth_abundance = truth_abundance
    scored_nodes = {node_id: dist for node_id, dist in distributions.items() if node_id in eval_node_truth}
    scored_truth = {node_id: eval_node_truth[node_id] for node_id in scored_nodes}
    classification = classification_scores(scored_nodes, scored_truth)
    predicted = _relative_from_profile(rows, float(summary["unclassified_fraction"]))
    truth_kind = (truth_abundance_meta or {}).get("truth_abundance_kind", "genome_abundance")
    truth_source = (truth_abundance_meta or {}).get(
        "truth_source",
        "realized" if truth_kind in {"per_read_taxon_id", "per_genome_fastq_bases"} else "requested",
    )
    abundance = abundance_scores(predicted, eval_truth_abundance, truth_source=truth_source)
    metrics = {
        "dataset": dataset,
        "hypothesis": hypothesis,
        "truth_source": abundance["truth_source"],
        "eval_rank": eval_rank,
        "r2": abundance["r2"],
        "r2_reason": abundance.get("unavailable_reasons", {}).get("r2"),
        "l1": abundance["l1"],
        "bray_curtis": abundance["bray_curtis"],
        "pearson": abundance["pearson"],
        "spearman": abundance["spearman"],
        "jaccard": abundance["jaccard"],
        "precision": classification["precision"],
        "recall": classification["recall"],
        "f1": classification["f1"],
        "accuracy": classification["accuracy"],
        "false_positive_rate": false_positive_report(scored_nodes, scored_truth)["false_positive_rate"],
        "neighbour_agreement": neighbour_agreement(edges, distributions),
        "unclassified_fraction": summary["unclassified_fraction"],
        "unclassified_bases": summary["unclassified_bases"],
        "n_nodes": classification["n_nodes"],
    }
    folder = benchmark / hypothesis / dataset
    folder.mkdir(parents=True, exist_ok=True)
    write_tsv(folder / "profile.tsv", rows, PROFILE_COLUMNS)
    assignments = []
    for node_id, dist in sorted(distributions.items()):
        if not dist:
            taxon_id, prob = 0, 0.0
        else:
            taxon_id = min(dist, key=lambda key: (-dist[key], key))
            prob = dist[taxon_id]
        assignments.append(
            {
                "node_id": node_id,
                "taxon_id": taxon_id,
                "probability": f"{prob:.6f}",
                "truth_taxon_id": eval_node_truth.get(node_id, ""),
                "length": lengths.get(node_id, 0),
            }
        )
    write_tsv(
        folder / "node_assignments.tsv",
        assignments,
        ["node_id", "taxon_id", "probability", "truth_taxon_id", "length"],
    )
    manifest = {
        "input_graph": INPUT_GRAPH,
        "graph_construction_method": GRAPH_CONSTRUCTION_METHOD,
        "k": 4,
        "assembler": "contigs already present in the dataset bundle",
        "tca_method": "kraken2 k-mer counts rolled to species, aggregation=probability_sum",
        "taxonomic_database": "kraken2 report shipped with the dataset",
        "taxonomy_database_version": spec["report"],
        "classifier": "kraken2",
        "resolver": hypothesis,
        "eval_rank": eval_rank,
        "resolver_parameters": {
            **resolver_parameters(hypothesis),
            **HYPOTHESIS_PARAMETERS.get(hypothesis, {}),
        },
        "profiling_method": (
            "length-weighted posterior; assigned_reads and unclassified_reads from node_reads"
            if node_reads is not None
            else "length-weighted posterior; assigned_reads is 0 because no read-to-graph map is in the bundle"
        ),
        "abundance_weight": "node_length * coverage" if node_coverage is not None else "node_length",
        "coverage": (
            "node_reads / node_length (0.0 for uncovered contigs)"
            if node_coverage is not None
            else "unused; relative abundance is the share of contig bases"
        ),
        "truth_abundance_source": (truth_abundance_meta or {}).get("truth_abundance_source", spec["abundance"]),
        "truth_abundance_kind": truth_kind,
        "truth_source": truth_source,
        "software_version": __version__,
        "graph_note": spec["graph_note"],
        "tocumg": tocumg,
        "colourings_used": describe_taxon_palette(n_colour_ids=tocumg.get("n_colours")),
        "metrics": metrics,
        "unclassified_reads": summary["unclassified_reads"],
    }
    (folder / "metrics.yaml").write_text(yaml.safe_dump(manifest, sort_keys=False), encoding="utf-8")
    (folder / "summary.tsv").write_text(
        "key\tvalue\n" + "\n".join(f"{key}\t{value}" for key, value in metrics.items()) + "\n",
        encoding="utf-8",
    )
    return metrics


SUMMARY_METRIC_COLUMNS = [
    "dataset",
    "hypothesis",
    "truth_source",
    "eval_rank",
    "r2",
    "r2_reason",
    "l1",
    "bray_curtis",
    "pearson",
    "spearman",
    "jaccard",
    "precision",
    "recall",
    "f1",
    "accuracy",
    "false_positive_rate",
    "neighbour_agreement",
    "unclassified_fraction",
]


def _write_summary_metrics(summary_dir: Path, rows: list[dict]) -> Path:
    summary_dir.mkdir(parents=True, exist_ok=True)
    path = summary_dir / "metrics.tsv"
    write_tsv(path, rows, SUMMARY_METRIC_COLUMNS)
    return path


def run_benchmark(
    data_root: Path,
    datasets: list[str],
    output: Path,
    intermediate: Path | None = None,
    *,
    max_nodes: int = DEFAULT_MAX_NODES,
) -> dict:
    """Run every requested dataset and write summary charts under ``output/summary``.

    Reusable tables go to ``intermediate``, which defaults to ``./intermediate``
    in the current directory rather than a path inside the source tree.
    """
    if intermediate is None:
        intermediate = Path("intermediate")
    intermediate = Path(intermediate)
    rows: list[dict] = []
    for name in datasets:
        if name not in DATASETS:
            raise KeyError(f"unknown dataset: {name}")
        rows.extend(run_dataset(data_root, name, intermediate=intermediate, benchmark=output, max_nodes=max_nodes))
    summary = output / "summary"
    _write_summary_metrics(summary, rows)
    write_summary_charts(rows, summary)
    compare = _abundance_compare(data_root, output, datasets)
    if compare:
        write_tsv(summary / "abundance_compare.tsv", compare, ["dataset", "hypothesis", "taxon_id", "name", "truth", "estimated"])
        write_abundance_chart(compare, summary)
    beats = compare_to_initial(rows)
    (summary / "versus_initial.yaml").write_text(yaml.safe_dump(beats, sort_keys=False), encoding="utf-8")
    return {"ok": True, "n_rows": len(rows), "beats": beats}


def compare_to_initial(rows: list[dict]) -> list[dict]:
    """A hypothesis beats the hard colouring only when both L1 and macro F1 improve."""
    baselines = {
        (row["dataset"], row.get("eval_rank", "S")): row
        for row in rows if row["hypothesis"] == "initial_colouring"
    }
    beats = []
    for row in rows:
        if row["hypothesis"] == "initial_colouring":
            continue
        dataset = row["dataset"]
        rank = row.get("eval_rank", "S")
        initial = baselines.get((dataset, rank))
        if initial is None:
            beats.append({
                "dataset": dataset, "hypothesis": row["hypothesis"], "eval_rank": rank,
                "l1": row["l1"], "f1": row["f1"], "initial_l1": None, "initial_f1": None,
                "beats_initial_l1": None, "beats_initial_f1": None, "beats_initial": None,
                "reason": "no initial colouring at this rank",
            })
            continue
        better_l1 = row["l1"] < initial["l1"]
        old_f1 = initial["f1"]
        new_f1 = row["f1"]
        better_f1 = old_f1 is not None and new_f1 is not None and new_f1 > old_f1
        beats.append(
            {
                "dataset": dataset,
                "hypothesis": row["hypothesis"],
                "l1": row["l1"],
                "f1": new_f1,
                "eval_rank": rank,
                "initial_l1": initial["l1"],
                "initial_f1": old_f1,
                "beats_initial_l1": better_l1,
                "beats_initial_f1": better_f1,
                "beats_initial": better_l1 and better_f1,
            }
        )
    return beats


def _abundance_compare(data_root: Path, output: Path, datasets: list[str]) -> list[dict]:
    rows = []
    for dataset in datasets:
        taxonomy = parse_kraken_report(
            (data_root / DATASETS[dataset]["report"]).read_text(encoding="utf-8"),
            source="kraken2",
            version=DATASETS[dataset]["report"],
        )
        abundance, _meta = load_truth_abundance(data_root, DATASETS[dataset], taxonomy)
        total = sum(abundance.values()) or 1.0
        abundance = {taxon_id: value / total for taxon_id, value in abundance.items()}
        for hypothesis in ABUNDANCE_CHART_HYPOTHESES:
            profile = output / hypothesis / dataset / "profile.tsv"
            if not profile.is_file():
                continue
            for row in read_tsv(profile):
                taxon_id = int(row["taxon_id"])
                if taxon_id == 0:
                    continue
                rows.append(
                    {
                        "dataset": dataset,
                        "hypothesis": hypothesis,
                        "taxon_id": taxon_id,
                        "name": row["name"],
                        "truth": abundance.get(taxon_id, 0.0),
                        "estimated": float(row["relative_abundance"]),
                    }
                )
    return rows
