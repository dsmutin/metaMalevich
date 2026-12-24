"""Mandatory: reproducible comparison of metaMalevich resolvers against raw Kraken 2."""

from __future__ import annotations

from pathlib import Path

import pytest

from metamalevich.compare import (
    DEFAULT_COMPARE_RESOLVERS,
    compare_bench_against_kraken2,
    compare_synthetic_bench,
    format_markdown_table,
)
from metamalevich.taxonomy import parse_taxdump

pytestmark = pytest.mark.mandatory


def _write_mini_taxdump(root: Path) -> Path:
    """Write a minimal valid NCBI TAXDUMP with two species under one genus + one separate genus."""
    root.mkdir(parents=True, exist_ok=True)
    # 1 (no rank) -> 2 (superkingdom) -> 543 (family) -> 561 (genus) -> 562, 564 (species)
    #                                                 -> 570 (genus) -> 573 (species)
    (root / "nodes.dmp").write_text(
        "\n".join(
            [
                "1\t|\t1\t|\tno rank\t|",
                "2\t|\t1\t|\tsuperkingdom\t|",
                "543\t|\t2\t|\tfamily\t|",
                "561\t|\t543\t|\tgenus\t|",
                "562\t|\t561\t|\tspecies\t|",
                "564\t|\t561\t|\tspecies\t|",
                "570\t|\t543\t|\tgenus\t|",
                "573\t|\t570\t|\tspecies\t|",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    (root / "names.dmp").write_text(
        "\n".join(
            [
                "1\t|\troot\t|\t\t|\tscientific name\t|",
                "2\t|\tBacteria\t|\t\t|\tscientific name\t|",
                "543\t|\tEnterobacteriaceae\t|\t\t|\tscientific name\t|",
                "561\t|\tEscherichia\t|\t\t|\tscientific name\t|",
                "562\t|\tEscherichia coli\t|\t\t|\tscientific name\t|",
                "564\t|\tEscherichia fergusonii\t|\t\t|\tscientific name\t|",
                "570\t|\tKlebsiella\t|\t\t|\tscientific name\t|",
                "573\t|\tKlebsiella pneumoniae\t|\t\t|\tscientific name\t|",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    return root


def _write_kraken_for_bench(bench_name: str, tmp_path: Path) -> tuple[Path, Path]:
    """Build bench once to inspect CFA node ids, then write a deterministic Kraken 2 output."""
    from metametro.bench.build import build
    from metametro.formats.cfa.io import load_cfa

    probe = build(bench_name, outdir=tmp_path / f"probe_{bench_name}")
    cfa = load_cfa(probe.outdir / "cfa")
    node_ids = [row["node_id"] for row in cfa.nodes]
    lengths = {nid: len(seq) for nid, seq in cfa.sequences.items()}
    assert len(node_ids) >= 3

    lines = []
    # Label first node with 562, second with 564 (same genus 561), third unclassified, rest 573.
    for idx, nid in enumerate(node_ids):
        length = lengths[nid]
        if idx == 0:
            lines.append(f"C\t{nid}\t562\t{length}\t562:80 564:20")
        elif idx == 1:
            lines.append(f"C\t{nid}\t564\t{length}\t564:70 562:30")
        elif idx == 2:
            lines.append(f"U\t{nid}\t0\t{length}\t0:10")
        else:
            lines.append(f"C\t{nid}\t573\t{length}\t573:90 562:10")

    kraken_path = tmp_path / f"{bench_name}.kraken"
    kraken_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return probe.outdir, kraken_path


def test_compare_synthetic_bench_runs_end_to_end_without_external_db(tmp_path: Path) -> None:
    """compare_synthetic_bench runs hard baseline vs graph resolvers across colouring sets."""
    taxdump = _write_mini_taxdump(tmp_path / "taxdump")
    _, kraken_path = _write_kraken_for_bench("bubble_strain_2", tmp_path)

    report = compare_synthetic_bench(
        "bubble_strain_2",
        workdir=tmp_path / "work",
        kraken_output=kraken_path,
        taxdump_dir=taxdump,
        resolvers=DEFAULT_COMPARE_RESOLVERS,
        colouring_sets=(
            ("kraken2",),
            ("kraken2", "composition_kmeans", "decaying"),
        ),
    )

    assert report["bench_name"] == "bubble_strain_2"
    assert report["baseline_resolver"] == "hard"
    assert len(report["rows"]) == len(DEFAULT_COMPARE_RESOLVERS) * 2

    # Every row records colourings_used and valid profile fractions summing to <= 1.0.
    for row in report["rows"]:
        assert row["colourings_used"]
        assert row["n_unitigs"] >= 3
        assert row["n_coloured_unitigs"] >= 2
        total_frac = sum(row["profile_fractions"].values())
        assert 0.0 < total_frac <= 1.0 + 1e-9

    # Colouring-set stability must be reported for every resolver.
    for resolver in DEFAULT_COMPARE_RESOLVERS:
        st = report["stability"][resolver]
        assert st["n_colouring_sets"] == 2
        assert st["stable"] is True
        assert st["max_profile_l1_diff"] == pytest.approx(0.0, abs=1e-9)

    md = format_markdown_table(report)
    assert "| Colourings | Resolver |" in md
    assert "`hard`" in md
    assert "`genus_plurality`" in md
    assert "`kraken2+composition_kmeans+decaying`" in md
    assert "stable (max profile L1 diff: 0.000000)" in md


def test_compare_bench_with_ncbi_gold_computes_real_metrics_and_deltas(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """When a bench has numeric NCBI gold labels, metrics and deltas vs hard are computed."""
    from metametro.bench import ground_truth, registry
    from metametro.bench.build import build
    from metametro.formats.cfa.io import load_cfa
    import yaml

    taxdump = _write_mini_taxdump(tmp_path / "taxdump")
    taxonomy = parse_taxdump(taxdump)
    _, kraken_path = _write_kraken_for_bench("synthetic_reads_2", tmp_path)

    built = build(
        "synthetic_reads_2",
        outdir=tmp_path / "bench_sr2",
        kraken_output=kraken_path,
        colourings=["kraken2", "composition_kmeans", "decaying"],
    )
    cfa = load_cfa(built.outdir / "cfa")
    gt_dir = built.outdir / "ground_truth"
    gt_dir.mkdir(exist_ok=True)
    # Assign valid NCBI species taxids as ground truth: first 3 nodes -> 562, remaining -> 573.
    gt_rows = ["node_id\ttaxon"]
    for idx, row in enumerate(cfa.nodes):
        tid = "562" if idx < 3 else "573"
        gt_rows.append(f"{row['node_id']}\t{tid}")
    (gt_dir / "taxon_nodes.tsv").write_text("\n".join(gt_rows) + "\n", encoding="utf-8")
    (gt_dir / "taxon_edges.tsv").write_text("edge_id\ttaxon\n", encoding="utf-8")
    (gt_dir / "taxon_values.tsv").write_text("taxon\n562\n573\n", encoding="utf-8")
    if hasattr(ground_truth, "write_gold_digest"):
        digest = ground_truth.write_gold_digest(built.outdir)
        manifest_path = built.outdir / "manifest.yaml"
        if manifest_path.is_file():
            manifest = yaml.safe_load(manifest_path.read_text(encoding="utf-8")) or {}
            manifest["gold_sha256"] = digest
            manifest_path.write_text(yaml.safe_dump(manifest, sort_keys=False), encoding="utf-8")
    if hasattr(registry, "canonical_gold"):
        monkeypatch.setattr(registry, "canonical_gold", lambda _name: None)

    report = compare_bench_against_kraken2(
        built.outdir,
        taxonomy,
        workdir=tmp_path / "cmp_sr2",
        resolvers=("hard", "genus_plurality", "gated_neighbour"),
        colouring_sets=(("kraken2",), ("kraken2", "composition_kmeans", "decaying")),
    )

    hard_row = next(r for r in report["rows"] if r["resolver"] == "hard" and r["colouring_set_label"] == "kraken2")
    gp_row = next(r for r in report["rows"] if r["resolver"] == "genus_plurality" and r["colouring_set_label"] == "kraken2")

    assert hard_row["solved"] is True
    assert hard_row["metrics"]["labelled"] == hard_row["n_unitigs"]
    assert hard_row["metrics"]["labelled"] > 0
    assert hard_row["metrics"]["unresolved"] is not None
    assert hard_row["metrics"]["genus_hits"] > 0
    assert hard_row["metrics"]["species_hits"] > 0
    assert hard_row["delta_vs_hard"]["genus_f1"] == pytest.approx(0.0, abs=1e-9)
    assert hard_row["delta_vs_hard"]["genus_profile_l1"] == pytest.approx(0.0, abs=1e-9)

    assert gp_row["solved"] is True
    assert gp_row["metrics"]["genus_profile_l1"] is not None
    expected_l1_delta = gp_row["metrics"]["genus_profile_l1"] - hard_row["metrics"]["genus_profile_l1"]
    assert gp_row["delta_vs_hard"]["genus_profile_l1"] == pytest.approx(expected_l1_delta, abs=1e-9)

    md = format_markdown_table(report)
    assert f"| {hard_row['metrics']['unresolved']} |" in md


def test_compare_validation_errors(tmp_path: Path) -> None:
    """compare_bench_against_kraken2 rejects invalid resolvers and missing kraken2 colouring."""
    taxdump = _write_mini_taxdump(tmp_path / "taxdump")
    taxonomy = parse_taxdump(taxdump)

    with pytest.raises(ValueError, match="unknown resolver"):
        compare_bench_against_kraken2(tmp_path, taxonomy, workdir=tmp_path / "w", resolvers=("hard", "nope"))

    with pytest.raises(ValueError, match="baseline 'hard'"):
        compare_bench_against_kraken2(tmp_path, taxonomy, workdir=tmp_path / "w", resolvers=("genus_plurality",))

    with pytest.raises(ValueError, match="kraken2"):
        compare_bench_against_kraken2(
            tmp_path,
            taxonomy,
            workdir=tmp_path / "w",
            resolvers=("hard",),
            colouring_sets=(("composition_kmeans",),),
        )
