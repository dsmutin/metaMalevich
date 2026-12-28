"""Mandatory tests for MetaMetro 0.42.0 integration, #200, #206, #257, and #334."""

from __future__ import annotations

import csv
from pathlib import Path
from unittest import mock

import pytest
import yaml

from metamalevich import bench
from metamalevich.colourings_used import describe_colourings
from metamalevich.reprofile import profile_nodes
from metamalevich.taxonomy import Taxon, Taxonomy


def _mini_taxonomy() -> Taxonomy:
    return Taxonomy(
        [
            Taxon(1, None, "R", "root", "test", "1"),
            Taxon(10, 1, "G", "GenusA", "test", "1"),
            Taxon(11, 10, "S", "SpeciesA", "test", "1"),
            Taxon(20, 1, "G", "GenusB", "test", "1"),
            Taxon(21, 20, "S", "SpeciesB", "test", "1"),
        ],
        source="test",
        version="1",
    )


@pytest.mark.mandatory
def test_profile_nodes_coverage_weighting_and_validation() -> None:
    """#200: node_coverage weights abundance by length * coverage and rejects invalid values."""
    tax = _mini_taxonomy()
    dists = {"n1": {11: 1.0}, "n2": {21: 1.0}}
    lengths = {"n1": 100, "n2": 300}

    rows_len, summary_len = profile_nodes(dists, lengths, tax)
    assert summary_len["weight"] == "node_length"
    rel_len = {r["taxon_id"]: r["relative_abundance"] for r in rows_len}
    assert rel_len[11] == pytest.approx(0.25)
    assert rel_len[21] == pytest.approx(0.75)

    # weight(n1) = 100 * 9.0 = 900, weight(n2) = 300 * 1.0 = 300 -> 0.75 / 0.25
    # Kills mutations weight = cov (9/10) and weight = length (1/4).
    rows_cov, summary_cov = profile_nodes(dists, lengths, tax, node_coverage={"n1": 9.0, "n2": 1.0})
    assert summary_cov["weight"] == "node_length * coverage"
    rel_cov = {r["taxon_id"]: r["relative_abundance"] for r in rows_cov}
    assert rel_cov[11] == pytest.approx(0.75)
    assert rel_cov[21] == pytest.approx(0.25)

    for bad in (-1.0, float("nan"), float("inf"), float("-inf")):
        with pytest.raises(ValueError, match="invalid coverage"):
            profile_nodes(dists, lengths, tax, node_coverage={"n1": bad, "n2": 1.0})


@pytest.mark.mandatory
def test_coverage_weighted_and_composition_genus_registered_and_run(tmp_path: Path) -> None:
    """#200 and #206: consistent coverage units (0 reads -> 0 weight) and genus-level propagation."""
    assert "coverage_weighted" in bench.HYPOTHESES
    assert "composition_genus" in bench.HYPOTHESES
    assert "coverage_weighted" in bench.HYPOTHESIS_PARAMETERS
    assert "composition_genus" in bench.HYPOTHESIS_PARAMETERS

    data_root = tmp_path / "data"
    (data_root / "reads").mkdir(parents=True)
    # Unequal lengths + a long zero-read contig c4 to catch unit mixing (reads vs bp).
    seq_a = "ACGTACGTACGTACGTACGTACGTACGTACGT"  # 32 bp
    seq_b = "TTTTCCCCGGGGAAAATTTTCCCCGGGGAAAATTTTCCCCGGGGAAAA"  # 48 bp
    seq_b_long = seq_b * 20  # 960 bp, 0 reads
    (data_root / "contigs.fa").write_text(
        f">c1\n{seq_a}\n>c2\n{seq_a}\n>c3\n{seq_b}\n>c4\n{seq_b_long}\n",
        encoding="utf-8",
    )
    (data_root / "report.txt").write_text(
        "100.00\t100\t0\tR\t1\troot\n"
        "50.00\t50\t0\tG\t10\t  GenusA\n"
        "50.00\t50\t50\tS\t11\t    SpeciesA\n"
        "50.00\t50\t0\tG\t20\t  GenusB\n"
        "50.00\t50\t50\tS\t21\t    SpeciesB\n",
        encoding="utf-8",
    )
    (data_root / "kraken.out").write_text(
        f"C\tc1\t11\t{len(seq_a)}\t11:10\n"
        f"U\tc2\t0\t{len(seq_a)}\t0:10\n"
        f"C\tc3\t21\t{len(seq_b)}\t21:10\n"
        f"C\tc4\t21\t{len(seq_b_long)}\t21:10\n",
        encoding="utf-8",
    )
    # Deliberately wrong gold length must not alter the FASTA-weighted profiles.
    (data_root / "truth.csv").write_text(
        "contig_id,taxon_id,length\n"
        "c1,11,99999\n"
        f"c2,11,{len(seq_a)}\n"
        f"c3,21,{len(seq_b)}\n"
        f"c4,21,{len(seq_b_long)}\n",
        encoding="utf-8",
    )
    (data_root / "abundance.csv").write_text(
        "genome_id,taxon_id,abundance\ng1,11,0.75\ng2,21,0.25\n", encoding="utf-8"
    )
    (data_root / "reads/r1.fastq").write_text("@r1\nACGTACGTACGT\n+\nIIIIIIIIIIII\n", encoding="utf-8")
    (data_root / "reads/r2.fastq").write_text("@r2\nACGT\n+\nIIII\n", encoding="utf-8")
    (data_root / "reads/reads_manifest.tsv").write_text(
        "genome_id\tread_file\ng1\tr1.fastq\ng2\tr2.fastq\n", encoding="utf-8"
    )

    spec = {
        "fasta": "contigs.fa",
        "kraken": "kraken.out",
        "report": "report.txt",
        "truth": "truth.csv",
        "abundance": "abundance.csv",
        "reads_dir": "reads",
        "reads_manifest": "reads/reads_manifest.tsv",
        "top_k": 2,
        "min_sim": 0.0,
        "graph_note": "synthetic test",
    }
    benchmark_dir = tmp_path / "benchmark"
    work_dir = tmp_path / "work"

    # c1: 75 reads (SpeciesA), c2: 0 reads (unclassified), c3: 25 reads (SpeciesB), c4: 0 reads (960 bp, SpeciesB).
    # Under consistent coverage_weighted: weight = length * (reads / length) = reads -> SpeciesA = 0.75, SpeciesB = 0.25.
    # Under length-weighted probability_sum: SpeciesA = 32 / (32 + 32 + 48 + 960) = 32/1072.
    with (
        mock.patch.dict(bench.DATASETS, {"synth": spec}, clear=False),
        mock.patch.object(
            bench,
            "map_reads_minimap2",
            return_value=({"c1": 75.0, "c2": 0.0, "c3": 25.0, "c4": 0.0}, 0.0),
        ),
    ):
        rows = bench.run_dataset(data_root, "synth", intermediate=work_dir, benchmark=benchmark_dir)
        bench._write_summary_metrics(benchmark_dir / "summary", rows)

    cov_manifest = yaml.safe_load(
        (benchmark_dir / "coverage_weighted/synth/metrics.yaml").read_text(encoding="utf-8")
    )
    assert cov_manifest["abundance_weight"] == "node_length * coverage"
    assert "0.0 for uncovered contigs" in cov_manifest["coverage"]

    def _read_profile(hyp: str) -> dict[int, float]:
        with (benchmark_dir / hyp / "synth/profile.tsv").open(encoding="utf-8") as fh:
            return {int(r["taxon_id"]): float(r["relative_abundance"]) for r in csv.DictReader(fh, delimiter="\t")}

    cov_prof = _read_profile("coverage_weighted")
    assert cov_prof[11] == pytest.approx(0.75)
    assert cov_prof[21] == pytest.approx(0.25)

    # Other hypotheses must remain strictly length-weighted (not polluted by node_coverage).
    ps_prof = _read_profile("probability_sum")
    assert ps_prof[11] == pytest.approx(32.0 / 1072.0)
    assert ps_prof[21] == pytest.approx(1008.0 / 1072.0)

    # #206: composition_genus propagates GENUS (10 = GenusA), never invents a species (11).
    comp_assignments = (
        benchmark_dir / "composition_genus/synth/node_assignments.tsv"
    ).read_text(encoding="utf-8")
    assert "c2\t10\t1.000000" in comp_assignments
    assert "c2\t11\t" not in comp_assignments

    comp_manifest = yaml.safe_load(
        (benchmark_dir / "composition_genus/synth/metrics.yaml").read_text(encoding="utf-8")
    )
    assert comp_manifest["eval_rank"] == "G"
    assert comp_manifest["metrics"]["accuracy"] == pytest.approx(1.0)
    assert comp_manifest["metrics"]["f1"] == pytest.approx(1.0)
    assert comp_manifest["metrics"]["l1"] < 2.0

    indexed = {r["hypothesis"]: r for r in rows}
    assert indexed["composition_genus"]["eval_rank"] == "G"
    assert "composition_genus" not in bench.ABUNDANCE_CHART_HYPOTHESES
    assert indexed["probability_sum"]["r2"] == pytest.approx(indexed["probability_sum"]["pearson"] ** 2)
    comparison = {r["hypothesis"]: r for r in bench.compare_to_initial(rows)}
    assert comparison["composition_genus"]["beats_initial"] is None
    assert comparison["composition_genus"]["reason"] == "no initial colouring at this rank"
    assert comparison["probability_sum"]["eval_rank"] == "S"
    row_names = {r["hypothesis"] for r in rows}
    assert {"coverage_weighted", "composition_genus"}.issubset(row_names)


@pytest.mark.mandatory
def test_legacy_samovar10_manifests_explicitly_marked() -> None:
    """#334: all 17 committed 0.4.1 samovar10 manifests carry legacy_snapshot metadata."""
    repo = Path(__file__).resolve().parents[1]
    manifests = sorted((repo / "benchmark").glob("*/samovar10/metrics.yaml"))
    assert len(manifests) == 17
    for path in manifests:
        data = yaml.safe_load(path.read_text(encoding="utf-8"))
        assert data.get("legacy_snapshot") is True, str(path)
        note = str(data.get("legacy_note", ""))
        assert "0.4.1" in note and "834b69e" in note, str(path)


@pytest.mark.mandatory
def test_colourings_used_supports_metametro_042_colourings() -> None:
    """MetaMetro 0.42.0 functional and evidence_assembly colourings resolve method and namespace."""
    entries = describe_colourings(["functional", "evidence_assembly"])
    by_name = {e["name"]: e for e in entries}
    assert by_name["functional"]["method"] == "Functional annotation (DIAMOND)"
    assert by_name["functional"]["namespace"] == "functional"
    assert by_name["evidence_assembly"]["method"] == "Cross-assembly evidence support"
    assert by_name["evidence_assembly"]["namespace"] == "evidence_support"


@pytest.mark.mandatory
def test_baselines_status_doc_present() -> None:
    """#257: written status/exclusion rationale for B1-B8, Tier-1, Tier-2 exists."""
    repo = Path(__file__).resolve().parents[1]
    doc = (repo / "docs/baselines-status.md").read_text(encoding="utf-8")
    for token in ("Bracken", "MetaPhlAn", "GraphBin2", "MetaCoAG", "Bifrost", "GGCAT"):
        assert token in doc
