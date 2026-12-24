"""Mandatory checks for length-weighted profiles."""

from __future__ import annotations

from pathlib import Path

import pytest

from metamalevich.reprofile import _partition, profile_nodes
from metamalevich.taxonomy import parse_kraken_report

pytestmark = pytest.mark.mandatory

REPORT = """\
100.00\t2\t0\tR\t1\troot
100.00\t2\t0\tS\t10\t  speciesA
"""


def test_unclassified_mass_is_counted_once() -> None:
    """Taxon 0 and the residual probability are the same unclassified bases."""
    taxonomy = parse_kraken_report(REPORT, source="toy", version="toy")
    rows, summary = profile_nodes({"n": {0: 0.25, 10: 0.75}}, {"n": 100}, taxonomy)
    assert summary["unclassified_bases"] == pytest.approx(25)
    assert summary["unclassified_fraction"] == pytest.approx(0.25)
    assert rows[0]["assigned_bases"] == pytest.approx(75)
    assert rows[0]["relative_abundance"] == pytest.approx(0.75)


def test_empty_distribution_is_unclassified() -> None:
    """A node with no colours contributes its whole length once."""
    taxonomy = parse_kraken_report(REPORT, source="toy", version="toy")
    rows, summary = profile_nodes({"n": {}}, {"n": 40}, taxonomy)
    assert rows == []
    assert summary["unclassified_bases"] == pytest.approx(40)


def test_argmax_taxon_zero_is_partitioned_as_shared_with_zero_mass_unclassified() -> None:
    """Taxon 0 at 0.7 with another taxon at 0.3 partitions as shared; taxon 0 stays unclassified."""
    taxonomy = parse_kraken_report(REPORT, source="toy", version="toy")
    dist = {0: 0.7, 10: 0.3}
    assert _partition(dist) == "shared"
    rows, summary = profile_nodes({"n": dist}, {"n": 100}, taxonomy)
    assert summary["unclassified_bases"] == pytest.approx(70)
    assert summary["unclassified_fraction"] == pytest.approx(0.7)
    assert len(rows) == 1
    assert rows[0]["taxon_id"] == 10
    assert rows[0]["assigned_bases"] == pytest.approx(30)
    assert rows[0]["shared_bases"] == pytest.approx(30)
    assert rows[0]["unique_bases"] == pytest.approx(0)
    assert rows[0]["ambiguous_bases"] == pytest.approx(0)


def test_posterior_interval_collapses_for_hard_labels_and_expands_for_soft_labels() -> None:
    """Hard assignments have zero posterior variance; soft assignments have positive 95% CI width."""
    taxonomy = parse_kraken_report(REPORT, source="toy", version="toy")
    hard_rows, _ = profile_nodes({"n1": {10: 1.0}, "n2": {10: 1.0}}, {"n1": 100, "n2": 50}, taxonomy)
    assert hard_rows[0]["abundance_ci_low"] == pytest.approx(150.0)
    assert hard_rows[0]["abundance_ci_high"] == pytest.approx(150.0)
    assert hard_rows[0]["relative_abundance_ci_low"] == pytest.approx(1.0)
    assert hard_rows[0]["relative_abundance_ci_high"] == pytest.approx(1.0)

    dists = {f"n{i}": {10: 0.6, 0: 0.4} for i in range(10)}
    lengths = {f"n{i}": 100 for i in range(10)}
    soft_rows, _ = profile_nodes(dists, lengths, taxonomy)
    row = soft_rows[0]
    assert 0.0 <= row["abundance_ci_low"] < row["assigned_bases"] < row["abundance_ci_high"] <= 1000.0
    assert 0.0 <= row["relative_abundance_ci_low"] < row["relative_abundance"] < row["relative_abundance_ci_high"] <= 1.0


def test_posterior_interval_covers_toy_true_profile() -> None:
    """On the 3-node toy graph, the 95% posterior intervals cover the true relative abundances."""
    from metamalevich.aggregate import normalize
    from metamalevich.resolve import resolve
    from metamalevich.toy import REPORT as TOY_REPORT

    taxonomy = parse_kraken_report(TOY_REPORT, source="toy", version="toy-report")
    evidence = {"n1": normalize({10: 10}), "n2": normalize({20: 6, 10: 4}), "n3": normalize({10: 10})}
    edges = [
        {"edge_id": "e1", "source": "n1", "target": "n2", "orientation": "++", "weight": 1.0},
        {"edge_id": "e2", "source": "n2", "target": "n1", "orientation": "++", "weight": 1.0},
        {"edge_id": "e3", "source": "n2", "target": "n3", "orientation": "++", "weight": 1.0},
        {"edge_id": "e4", "source": "n3", "target": "n2", "orientation": "++", "weight": 1.0},
    ]
    lengths = {"n1": 100, "n2": 100, "n3": 100}
    resolved = resolve(evidence, edges, "gated_neighbour")
    rows, _ = profile_nodes(resolved, lengths, taxonomy)
    by_taxon = {row["taxon_id"]: row for row in rows}
    true_rel = {10: 1.0, 20: 0.0}
    for taxon_id, truth in true_rel.items():
        row = by_taxon[taxon_id]
        assert row["relative_abundance_ci_low"] <= row["relative_abundance"] <= row["relative_abundance_ci_high"]
        assert row["relative_abundance_ci_low"] <= truth <= row["relative_abundance_ci_high"]


def test_profile_posterior_intervals_exact_width_and_clamping() -> None:
    """Analytical 95% CI uses z=1.959963984540054 and clamps to [0, total_length] and [0, 1]."""
    import math

    report = REPORT + "100.00\t2\t0\tS\t20\t  speciesB\n"
    taxonomy = parse_kraken_report(report, source="toy", version="toy")
    rows, _summary = profile_nodes(
        {
            "n1": {10: 0.9, 20: 0.1},
        },
        {"n1": 100},
        taxonomy,
    )
    by_taxon = {int(r["taxon_id"]): r for r in rows}
    half_width = 1.959963984540054 * math.sqrt(100.0 * 100.0 * 0.9 * 0.1)
    assert by_taxon[10]["abundance_ci_low"] == pytest.approx(90.0 - half_width)
    assert by_taxon[10]["abundance_ci_high"] == pytest.approx(100.0)
    assert by_taxon[10]["relative_abundance_ci_high"] == pytest.approx(1.0)
    assert by_taxon[20]["abundance_ci_low"] == pytest.approx(0.0)
    assert by_taxon[20]["relative_abundance_ci_low"] == pytest.approx(0.0)
    assert by_taxon[20]["abundance_ci_high"] == pytest.approx(10.0 + half_width)


def test_minimap2_counts_duplicate_names_and_wrapped_fastq(tmp_path: Path) -> None:
    """Each FASTQ record is counted once, including duplicate names and wrapped lines."""
    from metamalevich.read_map import map_reads_minimap2

    left = "ACGT" * 80
    right = "TGCA" * 80
    fasta = tmp_path / "nodes.fasta"
    fasta.write_text(f">n1\n{left}\n>n2\n{right}\n", encoding="utf-8")
    reads = tmp_path / "reads.fastq"
    reads.write_text(
        f"@same\n{left[:120]}\n{left[120:200]}\n+\n{'I' * 120}\n{'I' * 80}\n"
        f"@same\n{right[:200]}\n+\n{'I' * 200}\n"
        f"@lost\n{'G' * 200}\n+\n{'I' * 200}\n",
        encoding="utf-8",
    )
    node_reads, unmapped = map_reads_minimap2(fasta, [reads])
    assert node_reads.get("n1", 0.0) == pytest.approx(1.0)
    assert node_reads.get("n2", 0.0) == pytest.approx(1.0)
    assert unmapped == pytest.approx(1.0)


def test_empty_fastq_is_rejected(tmp_path: Path) -> None:
    """A compressed FASTQ with no records is not treated as a successful alignment."""
    import gzip
    from metamalevich.read_map import map_reads_minimap2

    fasta = tmp_path / "nodes.fasta"
    fasta.write_text(">n1\n" + "ACGT" * 40 + "\n", encoding="utf-8")
    empty = tmp_path / "empty.fastq.gz"
    with gzip.open(empty, "wt", encoding="utf-8") as handle:
        handle.write("")
    with pytest.raises(ValueError, match="no reads"):
        map_reads_minimap2(fasta, [empty])


def test_toy_graph_read_alignment_gives_nonzero_assigned_reads() -> None:
    """Reads aligned to toy nodes produce a non-zero assigned_reads count."""
    from metamalevich.read_map import map_reads_exact

    sequences = {
        "n1": "ACGTACGTAAAA",
        "n2": "TGCATGCAAAAA",
        "n3": "GGGGCCCCAAAA",
    }
    reads = [
        ("r1", "ACGTACGT"),
        ("r2", "TGCATGCA"),
        ("r3", "TTTTAAAA"),
        ("r4", "ACGT"),
    ]
    # r3 is absent from every node. r4 occurs on n1 only.
    node_reads, unmapped = map_reads_exact(sequences, reads)
    assert node_reads["n1"] == pytest.approx(2.0)
    assert node_reads["n2"] == pytest.approx(1.0)
    assert unmapped == pytest.approx(1.0)
    taxonomy = parse_kraken_report(REPORT, source="toy", version="toy")
    rows, summary = profile_nodes(
        {"n1": {10: 1.0}, "n2": {10: 1.0}, "n3": {}},
        {"n1": 12, "n2": 12, "n3": 12},
        taxonomy,
        node_reads=node_reads,
        unmapped_reads=unmapped,
    )
    assigned = sum(row["assigned_reads"] for row in rows)
    assert assigned == pytest.approx(3.0)
    assert summary["unclassified_reads"] == pytest.approx(1.0)
    assert assigned > 0


def test_profile_nodes_computes_assigned_and_unclassified_reads_on_toy_graph() -> None:
    """With read-to-node alignments on the toy graph, assigned_reads and unclassified_reads are non-zero and conserved."""
    report = REPORT + "100.00\t2\t0\tS\t20\t  speciesB\n"
    taxonomy = parse_kraken_report(report, source="toy", version="toy")
    distributions = {
        "n1": {10: 1.0},
        "n2": {10: 0.6, 20: 0.2, 0: 0.2},
        "n3": {},
    }
    lengths = {"n1": 100, "n2": 100, "n3": 100}
    node_reads = {"n1": 50.0, "n2": 30.0, "n3": 20.0}
    rows, summary = profile_nodes(
        distributions,
        lengths,
        taxonomy,
        node_reads=node_reads,
        unmapped_reads=10.0,
    )
    by_taxon = {int(r["taxon_id"]): r for r in rows}
    assert by_taxon[10]["assigned_reads"] == pytest.approx(50.0 + 18.0)
    assert by_taxon[20]["assigned_reads"] == pytest.approx(6.0)
    # unclassified: 20% of n2 (6) + all of n3 (20) + unmapped (10) = 36
    assert summary["unclassified_reads"] == pytest.approx(36.0)
    assert summary["read_weight"] == "node_reads"
    total_assigned = sum(r["assigned_reads"] for r in rows)
    assert total_assigned + summary["unclassified_reads"] == pytest.approx(110.0)

    with pytest.raises(ValueError, match="negative"):
        profile_nodes(distributions, lengths, taxonomy, node_reads={"n1": -1.0})


def test_profile_nodes_clamps_unclassified_reads_when_probs_exceed_one() -> None:
    """Unnormalized posteriors summing above 1 never yield negative unclassified_reads."""
    from metamalevich.taxonomy import Taxon, Taxonomy
    taxonomy = Taxonomy([Taxon(1, None, 'R', 'root', 't', '1'), Taxon(562, 1, 'S', 'Escherichia coli', 't', '1'), Taxon(1280, 1, 'S', 'Staphylococcus aureus', 't', '1')], source='t', version='1')
    _rows, summary = profile_nodes(
        {"n1": {562: 0.8, 1280: 0.5}},
        {"n1": 100},
        taxonomy,
        node_reads={"n1": 20},
        unmapped_reads=3,
    )
    assert summary["unclassified_reads"] == pytest.approx(3.0)
    assert summary["unclassified_bases"] == pytest.approx(0.0)


def test_write_hypothesis_records_unclassified_reads_in_metrics_yaml(tmp_path: Path) -> None:
    """bench._write_hypothesis forwards node_reads/unmapped_reads into metrics.yaml."""
    import yaml
    from metamalevich.bench import _write_hypothesis

    from metamalevich.taxonomy import Taxon, Taxonomy
    taxonomy = Taxonomy([Taxon(1, None, 'R', 'root', 't', '1'), Taxon(562, 1, 'S', 'Escherichia coli', 't', '1'), Taxon(1280, 1, 'S', 'Staphylococcus aureus', 't', '1')], source='t', version='1')
    _write_hypothesis(
        dataset="toy",
        spec={"report": "toy.report", "abundance": "toy.csv", "graph_note": "toy"},
        hypothesis="probability_sum",
        distributions={"n1": {562: 0.75}, "n2": {}},
        lengths={"n1": 100, "n2": 50},
        node_truth={"n1": 562, "n2": 562},
        truth_abundance={562: 1.0},
        edges=[],
        taxonomy=taxonomy,
        tocumg={"n_nodes": 2, "n_edges": 0},
        benchmark=tmp_path,
        report_path=tmp_path / "toy.report",
        node_reads={"n1": 40, "n2": 10},
        unmapped_reads=5,
    )
    manifest = yaml.safe_load((tmp_path / "probability_sum" / "toy" / "metrics.yaml").read_text(encoding="utf-8"))
    assert manifest["unclassified_reads"] == pytest.approx(25.0)
    assert "from node_reads" in manifest["profiling_method"]


def test_hypothesis_metrics_yaml_records_structured_colourings_used(tmp_path: Path) -> None:
    """#199: hypothesis metrics.yaml records the taxon palette as a colourings_used record."""
    import yaml
    from metamalevich.bench import _write_hypothesis

    from metamalevich.taxonomy import Taxon, Taxonomy

    taxonomy = Taxonomy(
        [Taxon(1, None, "R", "root", "t", "1"), Taxon(562, 1, "S", "Escherichia coli", "t", "1")],
        source="t",
        version="1",
    )
    _write_hypothesis(
        dataset="toy",
        spec={"report": "toy.report", "abundance": "toy.csv", "graph_note": "toy"},
        hypothesis="probability_sum",
        distributions={"n1": {562: 0.75}},
        lengths={"n1": 100},
        node_truth={"n1": 562},
        truth_abundance={562: 1.0},
        edges=[],
        taxonomy=taxonomy,
        tocumg={"n_nodes": 1, "n_edges": 0, "n_colours": 1},
        benchmark=tmp_path,
        report_path=tmp_path / "toy.report",
    )
    manifest = yaml.safe_load((tmp_path / "probability_sum" / "toy" / "metrics.yaml").read_text(encoding="utf-8"))
    (entry,) = manifest["colourings_used"]
    assert entry["name"] == "taxon"
    assert entry["namespace"] == "taxon"
    assert entry["source"]["tool"] == "metamalevich"
    assert entry["status"] == "applied"
    assert entry["n_colour_ids"] == 1
