"""Mandatory tests for MetaMetro 0.42.0 integration, #200, #206, #257, and #334."""

from __future__ import annotations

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
    """#200: node_coverage weights abundance by length * coverage and rejects negatives."""
    tax = _mini_taxonomy()
    dists = {"n1": {11: 1.0}, "n2": {21: 1.0}}
    lengths = {"n1": 100, "n2": 100}

    rows_len, _ = profile_nodes(dists, lengths, tax)
    rel_len = {r["taxon_id"]: r["relative_abundance"] for r in rows_len}
    assert rel_len[11] == pytest.approx(0.5)
    assert rel_len[21] == pytest.approx(0.5)

    rows_cov, _ = profile_nodes(dists, lengths, tax, node_coverage={"n1": 3.0, "n2": 1.0})
    rel_cov = {r["taxon_id"]: r["relative_abundance"] for r in rows_cov}
    assert rel_cov[11] == pytest.approx(0.75)
    assert rel_cov[21] == pytest.approx(0.25)

    with pytest.raises(ValueError, match="negative coverage"):
        profile_nodes(dists, lengths, tax, node_coverage={"n1": -1.0, "n2": 1.0})


@pytest.mark.mandatory
def test_coverage_weighted_and_composition_genus_registered_and_run(tmp_path: Path) -> None:
    """#200 and #206: both hypotheses are registered and write valid metrics.yaml."""
    assert "coverage_weighted" in bench.HYPOTHESES
    assert "composition_genus" in bench.HYPOTHESES
    assert "coverage_weighted" in bench.HYPOTHESIS_PARAMETERS
    assert "composition_genus" in bench.HYPOTHESIS_PARAMETERS

    data_root = tmp_path / "data"
    (data_root / "reads").mkdir(parents=True)
    seq_a = "ACGTACGTACGTACGTACGTACGTACGTACGT"
    seq_b = "TTTTCCCCGGGGAAAATTTTCCCCGGGGAAAA"
    (data_root / "contigs.fa").write_text(
        f">c1\n{seq_a}\n>c2\n{seq_a}\n>c3\n{seq_b}\n", encoding="utf-8"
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
        "C\tc1\t11\t32\t11:10\n"
        "U\tc2\t0\t32\t0:10\n"
        "C\tc3\t21\t32\t21:10\n",
        encoding="utf-8",
    )
    (data_root / "truth.csv").write_text(
        "contig_id,taxon_id,length\nc1,11,32\nc2,11,32\nc3,21,32\n", encoding="utf-8"
    )
    (data_root / "abundance.csv").write_text(
        "genome_id,taxon_id,abundance\ng1,11,0.75\ng2,21,0.25\n", encoding="utf-8"
    )
    (data_root / "reads/r1.fastq").write_text("@r1\nACGTACGTACGT\n+\nIIIIIIIIIIII\n", encoding="utf-8")
    (data_root / "reads/r2.fastq").write_text("@r2\nACGT\n+\nIIII\n", encoding="utf-8")
    (data_root / "reads/reads_manifest.tsv").write_text("genome_id\tread_file\ng1\tr1.fastq\ng2\tr2.fastq\n", encoding="utf-8")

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

    with (
        mock.patch.dict(bench.DATASETS, {"synth": spec}, clear=False),
        mock.patch.object(
            bench,
            "map_reads_minimap2",
            return_value=({"c1": 320.0, "c2": 32.0, "c3": 32.0}, 0.0),
        ),
    ):
        rows = bench.run_dataset(data_root, "synth", intermediate=work_dir, benchmark=benchmark_dir)
        bench._write_summary_metrics(benchmark_dir / "summary", rows)

    cov_manifest = yaml.safe_load(
        (benchmark_dir / "coverage_weighted/synth/metrics.yaml").read_text(encoding="utf-8")
    )
    assert cov_manifest["abundance_weight"] == "node_length * coverage"
    assert "node_reads / node_length" in cov_manifest["coverage"]

    comp_assignments = (
        benchmark_dir / "composition_genus/synth/node_assignments.tsv"
    ).read_text(encoding="utf-8")
    assert "c2\t11\t1.000000" in comp_assignments

    row_names = {r["hypothesis"] for r in rows}
    assert {"coverage_weighted", "composition_genus"}.issubset(row_names)
    summary_tsv = (benchmark_dir / "summary/metrics.tsv").read_text(encoding="utf-8")
    assert "coverage_weighted" in summary_tsv
    assert "composition_genus" in summary_tsv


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
def test_colourings_used_supports_metametro_042_namespaces() -> None:
    """MetaMetro 0.42.0 functional and cross-assembly namespaces are described."""
    entries = describe_colourings(["functional", "evidence_support", "assembly_source"])
    by_method = {e["name"]: e["method"] for e in entries}
    assert by_method["functional"] == "Functional annotation (DIAMOND)"
    assert by_method["evidence_support"] == "Cross-assembly coverage support"
    assert by_method["assembly_source"] == "Cross-assembly provenance"


@pytest.mark.mandatory
def test_baselines_status_doc_present() -> None:
    """#257: written status/exclusion rationale for B1-B8, Tier-1, Tier-2 exists."""
    repo = Path(__file__).resolve().parents[1]
    doc = (repo / "docs/baselines-status.md").read_text(encoding="utf-8")
    for token in ("Bracken", "MetaPhlAn", "GraphBin2", "MetaCoAG", "Bifrost", "GGCAT"):
        assert token in doc
