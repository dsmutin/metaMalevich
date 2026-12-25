"""Mandatory scores for classification and abundance."""

from __future__ import annotations

from pathlib import Path

import pytest

from metamalevich.evaluate import abundance_scores, classification_scores, neighbour_agreement

pytestmark = pytest.mark.mandatory


def test_neighbour_agreement_counts_matching_endpoints() -> None:
    """Agreement is the share of edges whose classified endpoints match."""
    edges = [{"source": "a", "target": "b"}, {"source": "b", "target": "c"}]
    predicted = {"a": {1: 1.0}, "b": {1: 1.0}, "c": {2: 1.0}}
    assert neighbour_agreement(edges, predicted) == pytest.approx(0.5)


def test_unpredicted_truth_taxon_scores_zero() -> None:
    """A species that is never predicted pulls the macro F1 down to include a zero."""
    predicted = {"a": {1: 1.0}, "b": {1: 1.0}}
    truth = {"a": 1, "b": 2}
    scores = classification_scores(predicted, truth)
    assert scores["precision"] == pytest.approx(0.25)
    assert scores["recall"] == pytest.approx(0.5)
    assert scores["f1"] == pytest.approx(1.0 / 3.0)
    assert scores["accuracy"] == pytest.approx(0.5)


def test_species_abundance_rolls_strains_into_the_species() -> None:
    """Chart truth uses the same species rollup as the scored profile."""
    from metamalevich.bench import species_abundance
    from metamalevich.taxonomy import parse_kraken_report

    report = "100.00\t2\t0\tR\t1\troot\n50.00\t1\t0\tS\t10\t  speciesA\n50.00\t1\t1\tS1\t100\t    strainA\n"
    taxonomy = parse_kraken_report(report, source="toy", version="toy")
    rolled = species_abundance(
        [
            {"taxon_id": "100", "genome_abundance": "0.2"},
            {"taxon_id": "10", "genome_abundance": "0.3"},
        ],
        taxonomy,
    )
    assert rolled == {10: 0.5}


def test_beats_initial_requires_both_l1_and_f1() -> None:
    """Lower L1 with a worse macro F1 does not count as beating the hard colouring."""
    from metamalevich.bench import ABUNDANCE_CHART_HYPOTHESES, compare_to_initial

    rows = [
        {"dataset": "d", "hypothesis": "initial_colouring", "l1": 0.2, "f1": 0.9},
        {"dataset": "d", "hypothesis": "probability_sum", "l1": 0.1, "f1": 0.95},
        {"dataset": "d", "hypothesis": "gated_neighbour", "l1": 0.05, "f1": 0.8},
    ]
    by_name = {row["hypothesis"]: row for row in compare_to_initial(rows)}
    assert by_name["probability_sum"]["beats_initial"] is True
    assert by_name["gated_neighbour"]["beats_initial"] is False
    assert by_name["gated_neighbour"]["beats_initial_l1"] is True
    assert "probability_sum" in ABUNDANCE_CHART_HYPOTHESES


def test_graph_provenance_names_the_4mer_cosine() -> None:
    """Manifest text names the graph that was actually built."""
    from metamalevich.bench import GRAPH_CONSTRUCTION_METHOD, INPUT_GRAPH
    from metamalevich.bridge import _display_path

    assert "4-mer" in INPUT_GRAPH
    assert "Jaccard" not in INPUT_GRAPH
    assert "4-mer" in GRAPH_CONSTRUCTION_METHOD
    assert _display_path(Path("/repo/intermediate/cfa"), Path("/repo")) == "intermediate/cfa"


def test_abundance_keeps_unclassified_mass() -> None:
    """Predicted taxon 0 stays in the L1 total instead of being rescaled away."""
    scores = abundance_scores({1: 0.5, 0: 0.5}, {1: 1.0})
    assert scores["l1"] == pytest.approx(1.0)


def _species_taxonomy():
    from metamalevich.taxonomy import parse_kraken_report

    report = (
        "100.00\t4\t0\tR\t1\troot\n"
        "50.00\t2\t1\tS\t10\t  Alpha\n"
        "25.00\t1\t1\tS1\t100\t    Alpha strain\n"
        "50.00\t2\t2\tS\t20\t  Beta\n"
    )
    return parse_kraken_report(report, source="toy", version="toy")


def test_read_manifest_abundance_rolls_strains_and_normalizes() -> None:
    """Per-read taxon ids roll to species and normalize by read length or count."""
    from metamalevich.bench import read_manifest_abundance

    taxonomy = _species_taxonomy()
    by_count = read_manifest_abundance(
        [
            {"read_id": "r1", "taxon_id": "100"},
            {"read_id": "r2", "taxon_id": "10"},
            {"read_id": "r3", "taxon_id": "20"},
            {"read_id": "r4", "taxon_id": "20"},
        ],
        taxonomy,
    )
    assert by_count == {10: pytest.approx(0.5), 20: pytest.approx(0.5)}

    by_len = read_manifest_abundance(
        [
            {"read_id": "r1", "taxon_id": "100", "read_length": "300"},
            {"read_id": "r2", "taxon_id": "20", "read_length": "100"},
        ],
        taxonomy,
    )
    assert by_len == {10: pytest.approx(0.75), 20: pytest.approx(0.25)}


def test_load_truth_abundance_prefers_reads_manifest_and_records_source(tmp_path: Path) -> None:
    """load_truth_abundance uses reads/simulation_manifest.tsv when present and falls back otherwise."""
    import yaml
    from metamalevich.bench import _write_hypothesis, load_truth_abundance

    taxonomy = _species_taxonomy()
    spec = {
        "report": "samovar10/kraken2/whole_contig.report",
        "abundance": "samovar10/ground_truth/genome_to_taxonomy.csv",
        "reads_manifest": "samovar10/reads/simulation_manifest.tsv",
        "graph_note": "test",
    }
    gt_dir = tmp_path / "samovar10" / "ground_truth"
    gt_dir.mkdir(parents=True)
    (gt_dir / "genome_to_taxonomy.csv").write_text(
        "taxon_id,genome_abundance\n10,0.2\n20,0.8\n",
        encoding="utf-8",
    )

    fallback_ab, fallback_meta = load_truth_abundance(tmp_path, spec, taxonomy)
    assert fallback_ab == {10: pytest.approx(0.2), 20: pytest.approx(0.8)}
    assert fallback_meta == {
        "truth_abundance_source": "samovar10/ground_truth/genome_to_taxonomy.csv",
        "truth_abundance_kind": "genome_abundance",
        "truth_source": "requested",
    }

    reads_dir = tmp_path / "samovar10" / "reads"
    reads_dir.mkdir(parents=True)
    (reads_dir / "simulation_manifest.tsv").write_text(
        "read_id\ttaxon_id\tread_length\nr1\t100\t750\nr2\t20\t250\n",
        encoding="utf-8",
    )

    read_ab, read_meta = load_truth_abundance(tmp_path, spec, taxonomy)
    assert read_ab == {10: pytest.approx(0.75), 20: pytest.approx(0.25)}
    assert read_meta == {
        "truth_abundance_source": "samovar10/reads/simulation_manifest.tsv",
        "truth_abundance_kind": "per_read_taxon_id",
        "truth_source": "realized",
    }

    out = tmp_path / "bench"
    _write_hypothesis(
        hypothesis="probability_sum",
        dataset="samovar10",
        distributions={"c1": {10: 1.0}},
        lengths={"c1": 100},
        taxonomy=taxonomy,
        edges=[],
        node_truth={"c1": 10},
        truth_abundance=read_ab,
        truth_abundance_meta=read_meta,
        benchmark=out,
        spec=spec,
        tocumg={},
        report_path=tmp_path / "r",
    )
    manifest = yaml.safe_load((out / "probability_sum" / "samovar10" / "metrics.yaml").read_text(encoding="utf-8"))
    assert manifest["truth_abundance_source"] == "samovar10/reads/simulation_manifest.tsv"
    assert manifest["truth_abundance_kind"] == "per_read_taxon_id"
    assert manifest["metrics"]["jaccard"] == pytest.approx(0.5)


def test_load_truth_abundance_counts_samovar10_genome_fastq_bases(tmp_path: Path) -> None:
    """A genome-level simulation manifest scores origin-genome reads, not a missing taxon_id column."""
    from metamalevich.bench import load_truth_abundance

    taxonomy = _species_taxonomy()
    spec = {
        "abundance": "samovar10/ground_truth/genome_to_taxonomy.csv",
        "reads_manifest": "samovar10/reads/simulation_manifest.tsv",
    }
    gt_dir = tmp_path / "samovar10" / "ground_truth"
    reads_dir = tmp_path / "samovar10" / "reads"
    gt_dir.mkdir(parents=True)
    reads_dir.mkdir(parents=True)
    (gt_dir / "genome_to_taxonomy.csv").write_text(
        "genome_id,taxon_id,taxon_name,genome_abundance\n11,10,,0.2\n22,20,,0.8\n",
        encoding="utf-8",
    )
    (reads_dir / "simulation_manifest.tsv").write_text(
        "genome_id\ttarget_bases\tquantity_x\tread_file\texists\n"
        "11\t6\t1\tg11.fastq\tTrue\n"
        "22\t3\t1\tg22.fastq\tTrue\n",
        encoding="utf-8",
    )
    (reads_dir / "g11.fastq").write_text("@r1\nACGTAC\n+\nIIIIII\n", encoding="utf-8")
    (reads_dir / "g22.fastq").write_text("@r2\nACG\n+\nIII\n", encoding="utf-8")
    abundance, meta = load_truth_abundance(tmp_path, spec, taxonomy)
    assert abundance == {10: pytest.approx(6 / 9), 20: pytest.approx(3 / 9)}
    assert meta == {
        "truth_abundance_source": "samovar10/reads/simulation_manifest.tsv",
        "truth_abundance_kind": "per_genome_fastq_bases",
        "truth_source": "realized",
    }
    (reads_dir / "g22.fastq").unlink()
    with pytest.raises(ValueError, match="missing or empty"):
        load_truth_abundance(tmp_path, spec, taxonomy)


def test_read_manifest_abundance_rejects_empty_and_mixed_length_rows() -> None:
    """Empty manifests and partially populated read_length columns raise ValueError."""
    from metamalevich.bench import read_manifest_abundance

    taxonomy = _species_taxonomy()
    with pytest.raises(ValueError, match="no read rows"):
        read_manifest_abundance([], taxonomy)
    with pytest.raises(ValueError, match="mixes rows"):
        read_manifest_abundance(
            [
                {"read_id": "r1", "taxon_id": "10", "read_length": "150"},
                {"read_id": "r2", "taxon_id": "20", "read_length": ""},
            ],
            taxonomy,
        )


def test_read_manifest_abundance_rejects_nan_and_inf_read_length() -> None:
    """Non-finite read_length values (nan/inf) raise ValueError."""
    from metamalevich.bench import read_manifest_abundance

    taxonomy = _species_taxonomy()
    for bad in ("nan", "inf", "-inf"):
        with pytest.raises(ValueError, match="finite"):
            read_manifest_abundance([{"taxon_id": "562", "read_length": bad}], taxonomy)


def test_abundance_scores_delegates_to_metametro_and_returns_jaccard(monkeypatch: pytest.MonkeyPatch) -> None:
    """evaluate.abundance_scores delegates to metametro.bench.scoring.abundance_scores and preserves keys."""
    import metametro.bench.scoring as mm_scoring
    import metamalevich.evaluate as ev

    predicted = {10: 0.6, 20: 0.4}
    truth = {10: 3.0, 20: 1.0, 30: 1.0}
    direct = mm_scoring.abundance_scores(predicted, truth)
    got = abundance_scores(predicted, truth)
    assert got == direct
    assert set(got) >= {
        "l1",
        "bray_curtis",
        "pearson",
        "spearman",
        "r2",
        "presence_f1",
        "presence_precision",
        "presence_recall",
        "jaccard",
    }
    assert got["jaccard"] == pytest.approx(2.0 / 3.0)

    # Verify real delegation (monkeypatching the imported MetaMetro helper is observed).
    calls: list[tuple[dict[int, float], dict[int, float], float]] = []

    def _spy(pred, tru, *, minimum: float = 0.0):
        calls.append((pred, tru, minimum))
        return direct

    monkeypatch.setattr(ev, "_metametro_abundance_scores", _spy)
    assert abundance_scores(predicted, truth, minimum=0.05) == direct
    assert calls == [(predicted, truth, 0.05)]


def test_abundance_scores_jaccard_edge_cases() -> None:
    """Jaccard handles empty profiles, exact match, disjoint sets, taxon 0, and minimum threshold."""
    from metamalevich.evaluate import jaccard

    # Empty profiles -> None with unavailable_reasons (MetaMetro 0.40.0, #1365)
    empty = abundance_scores({}, {})
    assert empty["jaccard"] is None
    assert empty["bray_curtis"] is None
    assert empty["presence_f1"] is None
    assert "jaccard" in empty["unavailable_reasons"]
    assert "bray_curtis" in empty["unavailable_reasons"]
    assert jaccard({}, {}) is None

    # Exact taxon set match (ignoring unclassified taxon 0) -> 1.0
    assert abundance_scores({0: 0.2, 10: 0.5, 20: 0.3}, {10: 0.1, 20: 0.9})["jaccard"] == pytest.approx(1.0)
    assert jaccard({0: 0.2, 10: 0.5, 20: 0.3}, {10: 0.1, 20: 0.9}) == pytest.approx(1.0)

    # Completely disjoint taxon sets -> 0.0
    assert abundance_scores({10: 1.0}, {20: 1.0})["jaccard"] == 0.0

    # Only unclassified mass -> 0.0
    assert abundance_scores({0: 1.0}, {10: 1.0})["jaccard"] == 0.0

    # Partial overlap distinguishes jaccard (0.5) from presence_f1 (2/3) and checks direct re-export (M04).
    import metametro.bench.scoring as mm_scoring
    assert jaccard is mm_scoring.jaccard
    assert jaccard({10: 0.5, 20: 0.5}, {10: 1.0}) == pytest.approx(0.5)
    assert abundance_scores({10: 0.5, 20: 0.5}, {10: 1.0})["presence_f1"] == pytest.approx(2.0 / 3.0)

    # Threshold ``minimum`` filters out trace taxa below or equal to the cutoff.
    assert abundance_scores({10: 0.95, 20: 0.05}, {10: 1.0}, minimum=0.05)["jaccard"] == pytest.approx(1.0)
    assert abundance_scores({10: 0.95, 20: 0.05}, {10: 1.0}, minimum=0.0)["jaccard"] == pytest.approx(0.5)


def test_run_benchmark_writes_jaccard_column_in_summary_metrics_tsv(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """summary/metrics.tsv written by run_benchmark includes the jaccard column and its values (M06)."""
    import csv
    import metamalevich.bench as bench

    row = {
        "dataset": "samovar10",
        "hypothesis": "probability_sum",
        "l1": 0.25,
        "bray_curtis": 0.125,
        "pearson": 0.9,
        "spearman": 0.85,
        "jaccard": 0.5,
        "precision": 0.8,
        "recall": 0.75,
        "f1": 0.77,
        "accuracy": 0.8,
        "false_positive_rate": 0.1,
        "neighbour_agreement": 0.9,
        "unclassified_fraction": 0.05,
    }
    init_row = {**row, "hypothesis": "initial_colouring", "l1": 0.4, "f1": 0.7, "jaccard": 0.25}
    monkeypatch.setattr(bench, "run_dataset", lambda *_a, **_kw: [init_row, row])
    monkeypatch.setattr(bench, "write_summary_charts", lambda *_a, **_kw: None)
    monkeypatch.setattr(bench, "_abundance_compare", lambda *_a, **_kw: [])

    out = tmp_path / "bench_out"
    bench.run_benchmark(tmp_path, ["samovar10"], out)
    with (out / "summary" / "metrics.tsv").open(encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        assert reader.fieldnames is not None
        assert "jaccard" in reader.fieldnames
        written = list(reader)
    assert len(written) == 2
    by_hyp = {r["hypothesis"]: float(r["jaccard"]) for r in written}
    assert by_hyp == {"initial_colouring": pytest.approx(0.25), "probability_sum": pytest.approx(0.5)}


@pytest.mark.mandatory
def test_abundance_scores_profiling_truth_and_truth_source(tmp_path: Path):
    from metamalevich.evaluate import (
        ProfilingTruth,
        TRUTH_SOURCES,
        abundance_scores,
        compare_requested_vs_realized,
        realized_truth_from_read_metadata,
        requested_truth_from_counts,
        score_profiling,
    )
    from metametro.errors import ContractError

    assert TRUTH_SOURCES == ("requested", "realized")

    # Plain dict keeps backward-compatible keys (no truth_source)
    plain = abundance_scores({10: 0.7, 20: 0.3}, {10: 0.7, 20: 0.3})
    assert "truth_source" not in plain
    assert plain["l1"] == pytest.approx(0.0)
    assert plain["jaccard"] == pytest.approx(1.0)

    # Explicit truth_source delegates to score_profiling
    req = requested_truth_from_counts({10: 70, 20: 30}, rank="species", origin="abundance.csv")
    assert isinstance(req, ProfilingTruth)
    assert req.source == "requested"
    scored_req = abundance_scores({10: 0.7, 20: 0.3}, req)
    assert scored_req["truth_source"] == "requested"
    assert scored_req["truth_rank"] == "species"
    assert scored_req["truth_origin"] == "abundance.csv"
    assert scored_req["l1"] == pytest.approx(0.0)
    # minimum is forwarded to score_profiling (M11)
    scored_min = abundance_scores({10: 0.7, 20: 0.3}, req, minimum=0.4)
    assert scored_min["jaccard"] == pytest.approx(1.0)
    scored_min_mismatch = abundance_scores({10: 0.7, 20: 0.3}, requested_truth_from_counts({10: 55, 20: 45}), minimum=0.4)
    assert scored_min_mismatch["jaccard"] == pytest.approx(0.5)

    scored_kw = abundance_scores({10: 0.5, 20: 0.5}, {10: 0.7, 20: 0.3}, truth_source="realized")
    assert scored_kw["truth_source"] == "realized"
    assert scored_kw["l1"] == pytest.approx(0.4)

    # Conflicting truth_source or invalid truth_source raises ContractError
    with pytest.raises(ContractError):
        abundance_scores({10: 1.0}, req, truth_source="realized")
    with pytest.raises(ContractError):
        abundance_scores({10: 1.0}, {10: 1.0}, truth_source="synthetic")

    # Realized truth from read metadata + requested vs realized comparison
    truth_tsv = tmp_path / "read_to_genome.tsv"
    truth_tsv.write_text(
        "read_id\tgenome_id\tsample_id\tambiguous\n"
        "r1\tg1\ts1\t0\n"
        "r2\tg1\ts1\t0\n"
        "r3\tg1\ts1\t0\n"
        "r4\tg2\ts1\t0\n",
        encoding="utf-8",
    )
    real = realized_truth_from_read_metadata(truth_tsv, {"g1": 10, "g2": 20}, origin="read_to_genome.tsv")
    assert real.source == "realized"
    assert real.total_fragments == 4
    assert real.ambiguous_skipped == 0
    assert real.abundances[10] == pytest.approx(0.75)
    assert real.abundances[20] == pytest.approx(0.25)

    diff = compare_requested_vs_realized(req, real)
    assert diff["l1"] == pytest.approx(0.10)
    assert score_profiling({10: 0.75, 20: 0.25}, real)["l1"] == pytest.approx(0.0)


@pytest.mark.mandatory
def test_bench_write_hypothesis_records_truth_source(tmp_path: Path):
    from metamalevich.bench import _write_hypothesis
    import yaml
    from metamalevich.taxonomy import Taxon, Taxonomy

    read_yaml = lambda p: yaml.safe_load(p.read_text(encoding="utf-8"))
    taxonomy = Taxonomy(
        [
            Taxon(1, None, "R", "root", "ncbi", "test"),
            Taxon(10, 1, "S", "Species A", "ncbi", "test"),
            Taxon(20, 1, "S", "Species B", "ncbi", "test"),
        ],
        source="ncbi",
        version="test",
    )
    spec = {
        "abundance": "abundance.csv",
        "genome_to_taxonomy": "g2t.csv",
        "truth_gfa": "truth.gfa",
        "kraken2": "kraken2.output",
        "report": "kraken2.report",
        "graph_note": "synthetic test",
    }
    report_path = tmp_path / "report.tsv"
    report_path.write_text("100.0\t1\t1\tR\t1\troot\n", encoding="utf-8")

    res_real = tmp_path / "bench_realized"
    metrics = _write_hypothesis(
        hypothesis="hard",
        dataset="demo",
        distributions={"u1": {10: 1.0}, "u2": {20: 1.0}},
        lengths={"u1": 75, "u2": 25},
        taxonomy=taxonomy,
        edges=[],
        node_truth={"u1": 10, "u2": 20},
        truth_abundance={10: 0.75, 20: 0.25},
        truth_abundance_meta={
            "truth_abundance_source": "reads/simulation_manifest.tsv",
            "truth_abundance_kind": "per_read_taxon_id",
            "truth_source": "realized",
        },
        benchmark=res_real,
        spec=spec,
        tocumg={"dir": "tocumg", "n_colours": 2},
        report_path=report_path,
    )
    assert metrics["truth_source"] == "realized"
    hyp_dir = res_real / "hard" / "demo"
    manifest_real = read_yaml(hyp_dir / "metrics.yaml")
    assert manifest_real["truth_source"] == "realized"
    assert manifest_real["metrics"]["truth_source"] == "realized"

    # Requested fallback when truth_source omitted in meta
    res_req = tmp_path / "bench_requested"
    metrics_req = _write_hypothesis(
        hypothesis="hard",
        dataset="demo",
        distributions={"u1": {10: 1.0}},
        lengths={"u1": 100},
        taxonomy=taxonomy,
        edges=[],
        node_truth={"u1": 10},
        truth_abundance={10: 1.0},
        truth_abundance_meta={
            "truth_abundance_source": "abundance.csv",
            "truth_abundance_kind": "genome_abundance",
        },
        benchmark=res_req,
        spec=spec,
        tocumg={"dir": "tocumg", "n_colours": 1},
        report_path=report_path,
    )
    assert metrics_req["truth_source"] == "requested"
    hyp_req = res_req / "hard" / "demo"
    manifest_req = read_yaml(hyp_req / "metrics.yaml")
    assert manifest_req["truth_source"] == "requested"
    assert manifest_req["metrics"]["truth_source"] == "requested"

    # Realized fallback inferred from truth_abundance_kind when truth_source omitted (M07)
    res_infer = tmp_path / "bench_inferred_realized"
    metrics_inf = _write_hypothesis(
        hypothesis="hard",
        dataset="demo",
        distributions={"u1": {10: 1.0}},
        lengths={"u1": 100},
        taxonomy=taxonomy,
        edges=[],
        node_truth={"u1": 10},
        truth_abundance={10: 1.0},
        truth_abundance_meta={
            "truth_abundance_source": "reads/simulation_manifest.tsv",
            "truth_abundance_kind": "per_read_taxon_id",
        },
        benchmark=res_infer,
        spec=spec,
        tocumg={"dir": "tocumg", "n_colours": 1},
        report_path=report_path,
    )
    assert metrics_inf["truth_source"] == "realized"

    # summary/metrics.tsv includes truth_source column and values (M04)
    from metamalevich.bench import _write_summary_metrics
    import csv
    _write_summary_metrics(res_real / "summary", [metrics, metrics_req])
    summary_tsv = res_real / "summary" / "metrics.tsv"
    with summary_tsv.open("r", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        assert "truth_source" in (reader.fieldnames or [])
        rows = list(reader)
    assert [r["truth_source"] for r in rows] == ["realized", "requested"]
