"""Mandatory: reproducible comparison of metaMalevich resolvers against raw Kraken 2."""

from __future__ import annotations

from pathlib import Path

import pytest

from metamalevich.compare import (
    DEFAULT_COMPARE_RESOLVERS,
    RAW_KRAKEN2_LABEL,
    _delta,
    _profile_l1,
    compare_bench_against_kraken2,
    compare_synthetic_bench,
    compute_colouring_stability,
    format_markdown_table,
    parse_raw_kraken2_calls,
    score_read_level_kraken2,
)
from metamalevich.taxonomy import parse_taxdump

pytestmark = pytest.mark.mandatory


def _write_mini_taxdump(root: Path) -> Path:
    """Write a minimal valid NCBI TAXDUMP with two species under one genus + one separate genus."""
    root.mkdir(parents=True, exist_ok=True)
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
    # Column 3 (classified call) intentionally differs from the minimum hitlist taxid on
    # idx == 1 (564 vs min 562) and idx >= 3 (573 vs min 562), so raw_kraken2 != unweighted hard.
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


def test_delta_and_profile_l1_and_parse_raw_kraken2_calls(tmp_path: Path) -> None:
    """Direct unit checks on _delta sign, _profile_l1 symmetry, and raw Kraken 2 parsing."""
    assert _delta(5, 8) == -3
    assert _delta(8, 5) == 3
    assert _delta(0.25, 0.75) == pytest.approx(-0.5)
    assert _delta(0.75, 0.25) == pytest.approx(0.5)
    assert _delta(None, 1.0) is None
    assert _delta(1.0, None) is None

    # Symmetric keys present only in left or only in right, with opposite-sign diffs.
    assert _profile_l1({"562": 0.7, "573": 0.2}, {"562": 0.3, "564": 0.5}) == pytest.approx(1.1)
    assert _profile_l1({"562": 0.2}, {"562": 0.8}) == pytest.approx(0.6)

    kr = tmp_path / "sample.kraken"
    kr.write_text(
        "C\tn1\t562\t100\t562:50 564:10\n"
        "U\tn2\t0\t80\t0:10\n"
        "C\tn3\t573\t90\t573:40 562:5\n",
        encoding="utf-8",
    )
    assert parse_raw_kraken2_calls(kr) == {"n1": 562, "n2": 0, "n3": 573}


def test_compare_synthetic_bench_bubble_strain_2_without_ncbi_gold(tmp_path: Path) -> None:
    """compare_synthetic_bench uses default colouring sets and marks non-NCBI gold as unsolved."""
    taxdump = _write_mini_taxdump(tmp_path / "taxdump")
    _, kraken_path = _write_kraken_for_bench("bubble_strain_2", tmp_path)

    # Call with default colouring_sets to ensure both sets are run by default.
    report = compare_synthetic_bench(
        "bubble_strain_2",
        workdir=tmp_path / "work",
        kraken_output=kraken_path,
        taxdump_dir=taxdump,
        resolvers=DEFAULT_COMPARE_RESOLVERS,
    )

    assert report["bench_name"] == "bubble_strain_2"
    assert report["baseline_resolver"] == RAW_KRAKEN2_LABEL
    assert report["colouring_sets"] == [["kraken2"], ["kraken2", "composition_kmeans", "decaying"]]
    # 1 raw_kraken2 baseline row + 5 resolvers * 2 colouring sets = 11 rows.
    assert len(report["rows"]) == 1 + len(DEFAULT_COMPARE_RESOLVERS) * 2

    raw_row = report["rows"][0]
    assert raw_row["resolver"] == RAW_KRAKEN2_LABEL
    assert raw_row["is_baseline"] is True
    # bubble_strain_2 gold uses bench names (taxon_1/taxon_2), not NCBI taxids -> solved is False.
    assert raw_row["solved"] is False
    assert raw_row["metrics"]["genus_f1"] is None

    # Verify each colouring set actually passed its own namespaces through _resolve_built.
    set0_hard = next(r for r in report["rows"] if r["resolver"] == "hard" and r["colouring_set_label"] == "kraken2")
    set1_hard = next(
        r
        for r in report["rows"]
        if r["resolver"] == "hard" and r["colouring_set_label"] == "kraken2+composition_kmeans+decaying"
    )
    assert [c["name"] for c in set0_hard["colourings_used"]] == ["kraken2"]
    assert {c["name"] for c in set1_hard["colourings_used"]} == {"kraken2", "composition_kmeans", "decaying"}
    assert set0_hard["solved"] is False

    # Raw Kraken 2 (col 3) differs from unweighted hit-list hard on bubble_strain_2.
    assert _profile_l1(raw_row["profile_fractions"], set0_hard["profile_fractions"]) > 0.1

    for resolver in DEFAULT_COMPARE_RESOLVERS:
        st = report["stability"][resolver]
        assert st["n_colouring_sets"] == 2
        assert st["all_solved"] is False
        assert st["stable"] is True
        assert st["max_profile_l1_diff"] == pytest.approx(0.0, abs=1e-9)

    md = format_markdown_table(report)
    assert "`raw_kraken2`" in md
    assert "no NCBI gold metrics evaluated" in md


def test_compare_bench_with_ncbi_gold_verifies_raw_baseline_metrics_and_signed_deltas(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """With numeric NCBI gold, raw_kraken2 beats unweighted hard and all signed deltas are verified."""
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
    # Gold matches column-3 Kraken 2 on most nodes: idx < 3 -> 562, idx >= 3 -> 573.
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
        kraken_output=kraken_path,
        workdir=tmp_path / "cmp_sr2",
        resolvers=DEFAULT_COMPARE_RESOLVERS,
        colouring_sets=(("kraken2",), ("kraken2", "composition_kmeans", "decaying")),
    )

    raw_row = report["rows"][0]
    assert raw_row["resolver"] == RAW_KRAKEN2_LABEL
    assert raw_row["is_baseline"] is True
    assert raw_row["solved"] is True

    by_res = {
        r["resolver"]: r
        for r in report["rows"]
        if r["colouring_set_label"] == "kraken2"
    }
    hard_row = by_res["hard"]
    gp_row = by_res["genus_plurality"]
    gn_row = by_res["gated_neighbour"]
    pc_row = by_res["path_consensus"]

    # Raw Kraken 2 (col 3) outperforms unweighted hit-list hard on species_hits and genus_profile_l1.
    assert raw_row["metrics"]["labelled"] == raw_row["n_unitigs"]
    assert raw_row["metrics"]["species_hits"] > hard_row["metrics"]["species_hits"]
    assert raw_row["metrics"]["genus_hits"] >= raw_row["metrics"]["species_hits"]
    assert raw_row["metrics"]["genus_f1"] > hard_row["metrics"]["genus_f1"]
    assert raw_row["metrics"]["genus_profile_l1"] < hard_row["metrics"]["genus_profile_l1"]

    # Verify exact signed deltas (value - raw_baseline) on every resolver with non-zero diffs.
    for row in (hard_row, gp_row, gn_row, pc_row):
        assert row["solved"] is True
        for key in ("species_hits", "species_f1", "genus_hits", "genus_f1", "genus_profile_l1", "unresolved"):
            expected = row["metrics"][key] - raw_row["metrics"][key]
            assert row["delta_vs_raw_kraken2"][key] == pytest.approx(expected, abs=1e-9)

    # Specifically assert non-zero negative genus_f1 delta and non-zero positive genus_profile_l1 delta.
    assert hard_row["delta_vs_raw_kraken2"]["species_hits"] < 0
    assert hard_row["delta_vs_raw_kraken2"]["genus_f1"] < -0.05
    assert hard_row["delta_vs_raw_kraken2"]["genus_profile_l1"] > 0.1
    assert gn_row["delta_vs_raw_kraken2"]["genus_profile_l1"] != hard_row["delta_vs_raw_kraken2"]["genus_profile_l1"]
    assert pc_row["delta_vs_raw_kraken2"]["genus_profile_l1"] != hard_row["delta_vs_raw_kraken2"]["genus_profile_l1"]

    # Check Markdown table: baseline row uses em-dash for deltas, non-baseline rows show explicit +/- signs.
    md = format_markdown_table(report)
    raw_line = next(line for line in md.splitlines() if line.startswith("| `raw_kraken2` |"))
    hard_line = next(line for line in md.splitlines() if line.startswith("| `kraken2` | `hard` |"))
    assert raw_line.count("| — |") == 2
    assert f"| {hard_row['delta_vs_raw_kraken2']['genus_f1']:+.3f} |" in hard_line
    assert f"| {hard_row['delta_vs_raw_kraken2']['genus_profile_l1']:+.3f} |" in hard_line
    assert "invariant (max profile L1 diff: 0.000000" in md
    assert "| Genus Jaccard |" in md
    assert raw_row["metrics"]["genus_profile_jaccard"] == pytest.approx(1.0)
    assert hard_row["metrics"]["genus_profile_jaccard"] is not None
    assert hard_row["metrics"]["exact_profile_jaccard"] is not None
    assert f"| {raw_row['metrics']['genus_profile_jaccard']:.3f} |" in raw_line


def test_stability_detects_profile_and_metric_divergence_and_formats_divergent() -> None:
    """compute_colouring_stability compares against set 0 and detects profile or metric divergence."""
    base_metrics = {
        "labelled": 10,
        "species_hits": 8,
        "species_f1": 0.8,
        "genus_hits": 9,
        "genus_f1": 0.9,
        "family_hits": 10,
        "deepest_recall": 0.9,
        "unresolved": 1,
        "genus_profile_l1": 0.1,
        "exact_profile_l1": 0.2,
    }
    # 3 sets where set 0 differs from sets 1 & 2 (sets 1 & 2 match each other) -> must detect divergence.
    rows = [
        {
            "colouring_set_label": "raw_kraken2",
            "resolver": "raw_kraken2",
            "is_baseline": True,
            "solved": True,
            "profile_fractions": {"562": 1.0},
            "metrics": base_metrics,
            "delta_vs_raw_kraken2": {k: 0 for k in base_metrics},
        },
        {
            "colouring_set_label": "set_a",
            "resolver": "hard",
            "is_baseline": False,
            "solved": True,
            "profile_fractions": {"562": 0.8, "573": 0.2},
            "metrics": base_metrics,
            "delta_vs_raw_kraken2": {k: 0 for k in base_metrics},
        },
        {
            "colouring_set_label": "set_b",
            "resolver": "hard",
            "is_baseline": False,
            "solved": True,
            "profile_fractions": {"562": 0.5, "573": 0.5},
            "metrics": base_metrics,
            "delta_vs_raw_kraken2": {k: 0 for k in base_metrics},
        },
        {
            "colouring_set_label": "set_c",
            "resolver": "hard",
            "is_baseline": False,
            "solved": True,
            "profile_fractions": {"562": 0.5, "573": 0.5},
            "metrics": base_metrics,
            "delta_vs_raw_kraken2": {k: 0 for k in base_metrics},
        },
    ]
    st = compute_colouring_stability(rows, ("hard",))
    assert st["hard"]["stable"] is False
    assert st["hard"]["max_profile_l1_diff"] == pytest.approx(0.6)

    md = format_markdown_table(
        {
            "rows": rows,
            "colouring_sets": [["a"], ["b"], ["c"]],
            "stability": st,
        }
    )
    assert "divergent (max profile L1 diff: 0.600000" in md

    # Identical profiles but differing metrics must also mark stable=False.
    alt_metrics = dict(base_metrics, genus_f1=0.5)
    metric_diff_rows = [
        dict(rows[1], profile_fractions={"562": 1.0}, metrics=base_metrics),
        dict(rows[2], profile_fractions={"562": 1.0}, metrics=alt_metrics),
    ]
    st_m = compute_colouring_stability(metric_diff_rows, ("hard",))
    assert st_m["hard"]["max_profile_l1_diff"] == pytest.approx(0.0)
    assert st_m["hard"]["stable"] is False


def test_compare_validation_errors(tmp_path: Path) -> None:
    """compare_bench_against_kraken2 validates resolvers, colouring_sets, and kraken_output."""
    taxdump = _write_mini_taxdump(tmp_path / "taxdump")
    taxonomy = parse_taxdump(taxdump)
    dummy_kraken = tmp_path / "dummy.kraken"
    dummy_kraken.write_text("", encoding="utf-8")

    with pytest.raises(ValueError, match="resolvers must not be empty"):
        compare_bench_against_kraken2(tmp_path, taxonomy, kraken_output=dummy_kraken, workdir=tmp_path / "w", resolvers=())

    with pytest.raises(ValueError, match="unknown resolver"):
        compare_bench_against_kraken2(
            tmp_path, taxonomy, kraken_output=dummy_kraken, workdir=tmp_path / "w", resolvers=("hard", "nope")
        )

    with pytest.raises(ValueError, match="colouring_sets must not be empty"):
        compare_bench_against_kraken2(
            tmp_path, taxonomy, kraken_output=dummy_kraken, workdir=tmp_path / "w", resolvers=("hard",), colouring_sets=()
        )

    with pytest.raises(ValueError, match="kraken2"):
        compare_bench_against_kraken2(
            tmp_path,
            taxonomy,
            kraken_output=dummy_kraken,
            workdir=tmp_path / "w",
            resolvers=("hard",),
            colouring_sets=(("composition_kmeans",),),
        )

    with pytest.raises(FileNotFoundError, match="Kraken 2 output file not found"):
        parse_raw_kraken2_calls(tmp_path / "missing.kraken")


def test_compare_propagates_bench_libraries_and_read_binning_baseline(tmp_path: Path) -> None:
    """#1372: compare reports bench_libraries and read-level Kraken 2 scores via read_binning."""
    import yaml

    taxdump = _write_mini_taxdump(tmp_path / "taxdump")
    bench_dir, kraken_path = _write_kraken_for_bench("bubble_strain_2", tmp_path)

    # Rebuild bench with kraken2 colouring and inject libraries + read_to_genome + taxon_values.
    from metametro.bench.build import build

    built = build(
        "bubble_strain_2",
        outdir=tmp_path / "built_b2",
        kraken_output=kraken_path,
        colourings=["kraken2"],
    )
    manifest_path = built.outdir / "manifest.yaml"
    manifest = yaml.safe_load(manifest_path.read_text(encoding="utf-8"))
    manifest["libraries"] = [
        {"library_id": "illumina_pe", "technology": "illumina", "layout": "PE", "sample_id": "S1"},
        {"library_id": "ont_se", "technology": "ont", "layout": "SE", "sample_id": "S1"},
    ]
    manifest_path.write_text(yaml.safe_dump(manifest, sort_keys=False), encoding="utf-8")

    gt_dir = built.outdir / "ground_truth"
    gt_dir.mkdir(parents=True, exist_ok=True)
    (gt_dir / "taxon_values.tsv").write_text(
        "taxon\trank\tname\tgenome\n562\tspecies\tEscherichia coli\tG1\n573\tspecies\tKlebsiella pneumoniae\tG2\n",
        encoding="utf-8",
    )
    (gt_dir / "read_to_genome.tsv").write_text(
        "read_id\tgenome_id\tambiguous\n"
        "r1/1\tG1\tno\n"
        "r1/2\tG1\tno\n"
        "r2/1\tG1\tno\n"
        "r3/1\tG1\tno\n"
        "r4/1\tG2\tno\n"
        "r5/1\tG1\tyes\n",
        encoding="utf-8",
    )
    read_kraken = tmp_path / "reads.kraken"
    read_kraken.write_text(
        "C\tr1/1\t562\t150\t562:50\n"  # TP at species & genus
        "C\tr1/2\t562\t150\t562:50\n"  # same fragment r1
        "C\tr2/1\t561\t150\t561:40\n"  # VP at species (genus ancestor), TP at genus
        "C\tr3/1\t573\t150\t573:40\n"  # FP at species & genus
        "U\tr4/1\t0\t150\t0:40\n"      # FN at species & genus
        "C\tr5/1\t562\t150\t562:50\n", # skipped (ambiguous=yes)
        encoding="utf-8",
    )

    taxonomy = parse_taxdump(taxdump)
    report_nodes = compare_bench_against_kraken2(
        built.outdir,
        taxonomy,
        kraken_output=kraken_path,
        workdir=tmp_path / "cmp_nodes",
        resolvers=("hard",),
        colouring_sets=(("kraken2",),),
        read_kraken_output=read_kraken,
        nodes_dmp=taxdump / "nodes.dmp",
    )
    report_tax = compare_bench_against_kraken2(
        built.outdir,
        taxonomy,
        kraken_output=kraken_path,
        workdir=tmp_path / "cmp_tax",
        resolvers=("hard",),
        colouring_sets=(("kraken2",),),
        read_kraken_output=read_kraken,
        nodes_dmp=None,
    )

    assert report_nodes["libraries"] == [
        {"library_id": "illumina_pe", "technology": "illumina", "layout": "PE", "sample_id": "S1"},
        {"library_id": "ont_se", "technology": "ont", "layout": "SE", "sample_id": "S1"},
    ]
    assert report_tax["libraries"] == report_nodes["libraries"]

    rb = report_nodes["read_binning_baseline"]
    assert rb is not None
    assert rb["ranks"] == report_tax["read_binning_baseline"]["ranks"]

    sp = rb["ranks"]["species"]
    assert sp["total"] == 4
    assert sp["tp"] == 1
    assert sp["fp"] == 1
    assert sp["fn"] == 1
    assert sp["vp"] == 1
    assert sp["ambiguous_skipped"] == 1
    assert sp["sensitivity"] == pytest.approx(0.25)
    assert sp["ppv"] == pytest.approx(0.5)
    assert sp["coverage"] == pytest.approx(0.75)

    gn = rb["ranks"]["genus"]
    assert gn["total"] == 4
    assert gn["tp"] == 2
    assert gn["fp"] == 1
    assert gn["fn"] == 1
    assert gn["vp"] == 0
    assert gn["sensitivity"] == pytest.approx(0.5)
    assert gn["ppv"] == pytest.approx(2.0 / 3.0)

    md = format_markdown_table(report_nodes)
    assert "Libraries: `illumina_pe` (illumina/PE, sample=S1), `ont_se` (ont/SE, sample=S1)." in md
    assert "Read-level Kraken 2 baseline (`metametro.bench.scoring.read_binning`):" in md
    # N3 (M11): assert full Sensitivity, PPV, F1, Coverage columns in order.
    assert "| `species` | 4 | 1 | 1 | 1 | 1 | 0.250 | 0.500 | 0.333 | 0.750 |" in md
    assert "| `genus` | 4 | 2 | 1 | 1 | 0 | 0.500 | 0.667 | 0.571 | 0.750 |" in md


def test_score_read_level_kraken2_absent_vs_explicit_errors(tmp_path: Path) -> None:
    """#1372: absent read-level inputs return None; explicit requests fail loudly if truth is missing."""
    taxdump = _write_mini_taxdump(tmp_path / "taxdump")
    taxonomy = parse_taxdump(taxdump)
    empty_bench = tmp_path / "empty_bench"
    empty_bench.mkdir()

    assert score_read_level_kraken2(empty_bench, taxonomy=taxonomy) is None

    read_kraken = tmp_path / "reads.kraken"
    read_kraken.write_text("C\tr1\t562\t150\t562:50\n", encoding="utf-8")
    with pytest.raises(FileNotFoundError, match="read_to_genome.tsv"):
        score_read_level_kraken2(empty_bench, read_kraken_output=read_kraken, taxonomy=taxonomy)

    gt = empty_bench / "ground_truth"
    gt.mkdir()
    (gt / "read_to_genome.tsv").write_text("read_id\tgenome_id\n1\tG1\n", encoding="utf-8")
    with pytest.raises(ValueError, match="genome_to_taxid"):
        score_read_level_kraken2(empty_bench, read_kraken_output=read_kraken, taxonomy=taxonomy)


def test_score_read_level_kraken2_nodes_dmp_matches_metametro_directly_and_missing_nodes_raises(
    tmp_path: Path,
) -> None:
    """#1374 N1 (M03) & N7: nodes_dmp branch matches score_kraken2_output with taxonomy=None; missing nodes_dmp raises FileNotFoundError."""
    from metametro.bench.scoring.read_binning import score_kraken2_output

    taxdump = _write_mini_taxdump(tmp_path / "taxdump")
    nodes_dmp = taxdump / "nodes.dmp"
    taxonomy = parse_taxdump(taxdump)

    bench = tmp_path / "bench"
    gt = bench / "ground_truth"
    gt.mkdir(parents=True)
    r2g = gt / "read_to_genome.tsv"
    r2g.write_text(
        "read_id\tgenome_id\tambiguous\n"
        "r1/1\tG1\tno\n"
        "r1/2\tG1\tno\n"
        "r2/1\tG1\tno\n"
        "r3/1\tG2\tno\n",
        encoding="utf-8",
    )
    (gt / "taxon_values.tsv").write_text(
        "taxon\trank\tname\tgenome\n562\tspecies\tEscherichia coli\tG1\n573\tspecies\tKlebsiella pneumoniae\tG2\n",
        encoding="utf-8",
    )
    read_kraken = tmp_path / "reads.kraken"
    read_kraken.write_text(
        "C\tr1/1\t562\t150\t562:50\n"
        "C\tr1/2\t562\t150\t562:50\n"
        "C\tr2/1\t561\t150\t561:40\n"
        "C\tr3/1\t573\t150\t573:40\n",
        encoding="utf-8",
    )

    # N1 (M03): taxonomy=None forces the nodes_dmp branch; verify exact match with MetaMetro's score_kraken2_output.
    res = score_read_level_kraken2(
        bench,
        read_kraken_output=read_kraken,
        nodes_dmp=nodes_dmp,
        taxonomy=None,
        ranks=("species", "genus"),
    )
    assert res is not None
    expected_sp = score_kraken2_output(
        read_kraken, r2g, {"G1": 562, "G2": 573}, nodes_dmp, rank="species", truth_source="read_to_genome.tsv"
    ).to_dict()
    expected_gn = score_kraken2_output(
        read_kraken, r2g, {"G1": 562, "G2": 573}, nodes_dmp, rank="genus", truth_source="read_to_genome.tsv"
    ).to_dict()
    assert res["ranks"]["species"] == expected_sp
    assert res["ranks"]["genus"] == expected_gn

    # N7: explicit nonexistent nodes_dmp raises FileNotFoundError even when taxonomy is supplied.
    missing_nodes = tmp_path / "does_not_exist" / "nodes.dmp"
    with pytest.raises(FileNotFoundError, match="nodes.dmp"):
        score_read_level_kraken2(bench, read_kraken_output=read_kraken, nodes_dmp=missing_nodes, taxonomy=taxonomy)
    with pytest.raises(FileNotFoundError, match="nodes.dmp"):
        score_read_level_kraken2(bench, read_kraken_output=read_kraken, nodes_dmp=missing_nodes, taxonomy=None)


def test_score_read_level_kraken2_mate_conflict_raises_contract_error_in_taxonomy_branch(
    tmp_path: Path,
) -> None:
    """#1374 N6: conflicting truth genomes for paired mates raise ContractError in both Taxonomy and nodes_dmp branches."""
    from metametro.errors import ContractError

    taxdump = _write_mini_taxdump(tmp_path / "taxdump")
    taxonomy = parse_taxdump(taxdump)

    bench = tmp_path / "bench_conflict"
    gt = bench / "ground_truth"
    gt.mkdir(parents=True)
    (gt / "read_to_genome.tsv").write_text(
        "read_id\tgenome_id\tambiguous\n"
        "r1/1\tG1\tno\n"
        "r1/2\tG2\tno\n",
        encoding="utf-8",
    )
    (gt / "taxon_values.tsv").write_text(
        "taxon\trank\tname\tgenome\n562\tspecies\tEscherichia coli\tG1\n573\tspecies\tKlebsiella pneumoniae\tG2\n",
        encoding="utf-8",
    )
    read_kraken = tmp_path / "reads.kraken"
    read_kraken.write_text("C\tr1/1\t562\t150\t562:50\nC\tr1/2\t562\t150\t562:50\n", encoding="utf-8")

    with pytest.raises(ContractError, match="conflicting truth taxids"):
        score_read_level_kraken2(bench, read_kraken_output=read_kraken, nodes_dmp=None, taxonomy=taxonomy)
    with pytest.raises(ContractError, match="conflicting truth taxids"):
        score_read_level_kraken2(bench, read_kraken_output=read_kraken, nodes_dmp=taxdump / "nodes.dmp", taxonomy=None)


def test_score_read_level_kraken2_autodiscovery_and_custom_ranks(tmp_path: Path) -> None:
    """#1374 N4 (M15, M18), N5 (M19) & N8: auto-discover reads/kraken2.output, kraken2/reads.kraken, reads/ground_truth/read_to_genome.tsv, reads/metadata.tsv, and non-default ranks."""
    taxdump = _write_mini_taxdump(tmp_path / "taxdump")
    taxonomy = parse_taxdump(taxdump)

    # Case A: reads/kraken2.output + reads/ground_truth/read_to_genome.tsv + custom rank ("family",)
    bench_a = tmp_path / "bench_a"
    (bench_a / "reads" / "ground_truth").mkdir(parents=True)
    (bench_a / "ground_truth").mkdir(parents=True)
    (bench_a / "ground_truth" / "taxon_values.tsv").write_text(
        "taxon\trank\tname\tgenome\n562\tspecies\tEscherichia coli\tG1\n",
        encoding="utf-8",
    )
    (bench_a / "reads" / "ground_truth" / "read_to_genome.tsv").write_text(
        "read_id\tgenome_id\n"
        "r1\tG1\n"
        "r2\tG1\n",
        encoding="utf-8",
    )
    (bench_a / "reads" / "kraken2.output").write_text(
        "C\tr1\t573\t150\t573:40\n"  # different genus/species, SAME family (543)!
        "U\tr2\t0\t150\t0:40\n",
        encoding="utf-8",
    )

    res_a = score_read_level_kraken2(bench_a, taxonomy=taxonomy, ranks=("family",))
    assert res_a is not None
    assert res_a["kraken_output"] == str(bench_a / "reads" / "kraken2.output")
    assert res_a["read_to_genome"] == str(bench_a / "reads" / "ground_truth" / "read_to_genome.tsv")
    assert list(res_a["ranks"]) == ["family"]
    fam = res_a["ranks"]["family"]
    assert fam["total"] == 2
    assert fam["tp"] == 1
    assert fam["fp"] == 0
    assert fam["fn"] == 1
    assert fam["sensitivity"] == pytest.approx(0.5)
    assert fam["ppv"] == pytest.approx(1.0)

    # Case B: kraken2/reads.kraken + reads/metadata.tsv (N8)
    bench_b = tmp_path / "bench_b"
    (bench_b / "kraken2").mkdir(parents=True)
    (bench_b / "reads").mkdir(parents=True)
    (bench_b / "ground_truth").mkdir(parents=True)
    (bench_b / "ground_truth" / "taxon_values.tsv").write_text(
        "taxon\trank\tname\tgenome\n562\tspecies\tEscherichia coli\tG1\n",
        encoding="utf-8",
    )
    (bench_b / "reads" / "metadata.tsv").write_text(
        "read_id\tgenome_id\n"
        "r1\tG1\n",
        encoding="utf-8",
    )
    (bench_b / "kraken2" / "reads.kraken").write_text(
        "C\tr1\t562\t150\t562:50\n",
        encoding="utf-8",
    )

    res_b = score_read_level_kraken2(bench_b, nodes_dmp=taxdump / "nodes.dmp")
    assert res_b is not None
    assert res_b["kraken_output"] == str(bench_b / "kraken2" / "reads.kraken")
    assert res_b["read_to_genome"] == str(bench_b / "reads" / "metadata.tsv")
    assert res_b["ranks"]["species"]["tp"] == 1
    assert res_b["ranks"]["species"]["total"] == 1


def test_compare_synthetic_bench_forwards_read_level_arguments(tmp_path: Path) -> None:
    """#1374 N2 (M09) & N5 (M19): compare_synthetic_bench forwards read_kraken_output, read_to_genome, genome_to_taxid, and read_binning_ranks."""
    taxdump = _write_mini_taxdump(tmp_path / "taxdump")
    _, kraken_path = _write_kraken_for_bench("bubble_strain_2", tmp_path)

    r2g = tmp_path / "custom_r2g.tsv"
    r2g.write_text("read_id\tgenome_id\nr1\tG1\nr2\tG2\n", encoding="utf-8")
    read_kraken = tmp_path / "custom_reads.kraken"
    read_kraken.write_text("C\tr1\t562\t150\t562:50\nC\tr2\t562\t150\t562:50\n", encoding="utf-8")

    report = compare_synthetic_bench(
        "bubble_strain_2",
        workdir=tmp_path / "work_synth",
        kraken_output=kraken_path,
        taxdump_dir=taxdump,
        resolvers=("hard",),
        colouring_sets=(("kraken2",),),
        read_kraken_output=read_kraken,
        read_to_genome=r2g,
        genome_to_taxid={"G1": 562, "G2": 573},
        read_binning_ranks=("family", "species"),
    )
    rb = report["read_binning_baseline"]
    assert rb is not None
    assert rb["kraken_output"] == str(read_kraken)
    assert rb["read_to_genome"] == str(r2g)
    assert list(rb["ranks"]) == ["family", "species"]
    # Both G1 (562) and G2 (573) belong to family 543 -> 2/2 TP at family; 1/2 TP + 1/2 FP at species.
    assert rb["ranks"]["family"]["tp"] == 2
    assert rb["ranks"]["family"]["fp"] == 0
    assert rb["ranks"]["species"]["tp"] == 1
    assert rb["ranks"]["species"]["fp"] == 1


def test_extract_flat_metrics_none_and_compute_deltas_jaccard_signs() -> None:
    """Empty metrics expose None jaccard keys (M12) and deltas preserve sign (M15, M16)."""
    from metamalevich.compare import _compute_deltas, _extract_flat_metrics

    empty = _extract_flat_metrics(None)
    assert "genus_profile_jaccard" in empty and empty["genus_profile_jaccard"] is None
    assert "exact_profile_jaccard" in empty and empty["exact_profile_jaccard"] is None

    baseline = {
        **empty,
        "species_hits": 4,
        "species_f1": 0.5,
        "genus_hits": 6,
        "genus_f1": 0.75,
        "family_hits": 8,
        "deepest_recall": 0.8,
        "unresolved": 2,
        "genus_profile_l1": 0.4,
        "exact_profile_l1": 0.6,
        "genus_profile_jaccard": 0.5,
        "exact_profile_jaccard": 0.75,
    }
    candidate = {
        **baseline,
        "genus_profile_jaccard": 0.8,
        "exact_profile_jaccard": 0.25,
    }
    deltas = _compute_deltas(candidate, baseline)
    assert deltas["genus_profile_jaccard"] == pytest.approx(+0.3)
    assert deltas["exact_profile_jaccard"] == pytest.approx(-0.5)


def test_format_markdown_table_positional_cells_for_genus_jaccard() -> None:
    """Positional Markdown parsing catches missing separator, swapped cells, or exact/genus mix-ups (M18-M20, M22)."""
    base_m = {
        "labelled": 10,
        "species_hits": 5,
        "species_f1": 0.500,
        "genus_hits": 7,
        "genus_f1": 0.700,
        "family_hits": 8,
        "deepest_recall": 0.800,
        "unresolved": 2,
        "genus_profile_l1": 0.300,
        "exact_profile_l1": 0.600,
        "genus_profile_jaccard": 0.625,
        "exact_profile_jaccard": 0.250,
    }
    cand_m = {
        **base_m,
        "genus_f1": 0.820,
        "genus_profile_l1": 0.425,
        "genus_profile_jaccard": 0.375,
        "exact_profile_jaccard": 0.750,
    }
    report = {
        "colouring_sets": [["kraken2"]],
        "rows": [
            {
                "colouring_set_label": "raw_kraken2",
                "resolver": "raw_kraken2",
                "is_baseline": True,
                "solved": True,
                "metrics": base_m,
                "delta_vs_raw_kraken2": {k: 0 for k in base_m},
            },
            {
                "colouring_set_label": "kraken2",
                "resolver": "hard",
                "is_baseline": False,
                "solved": True,
                "metrics": cand_m,
                "delta_vs_raw_kraken2": {
                    **{k: 0 for k in base_m},
                    "genus_f1": 0.120,
                    "genus_profile_l1": 0.125,
                    "genus_profile_jaccard": -0.250,
                    "exact_profile_jaccard": 0.500,
                },
            },
        ],
        "stability": {"hard": {"stable": True, "all_solved": True, "max_profile_l1_diff": 0.0}},
    }
    lines = format_markdown_table(report).splitlines()

    def _cells(line: str) -> list[str]:
        assert line.startswith("| ") and line.endswith(" |")
        return [part.strip() for part in line[1:-1].split("|")]

    header = _cells(lines[0])
    sep = _cells(lines[1])
    raw_cells = _cells(lines[2])
    hard_cells = _cells(lines[3])

    assert len(header) == 13
    assert len(sep) == 13
    assert len(raw_cells) == 13
    assert len(hard_cells) == 13
    assert header[-2:] == ["Δ Genus L1", "Genus Jaccard"]
    assert sep == ["---", "---", *(["---:"] * 11)]
    assert raw_cells[-2:] == ["—", "0.625"]
    assert hard_cells[-2:] == ["+0.125", "0.375"]


@pytest.mark.mandatory
def test_realized_truth_for_bench_and_compare_truth_sources(tmp_path: Path):
    """#1377: realized_truth_for_bench & compare_bench_against_kraken2 attach ProfilingTruth realized scores."""
    from metamalevich.compare import (
        compare_bench_against_kraken2,
        format_markdown_table,
        realized_truth_for_bench,
    )
    from metametro.bench.build import build

    taxdump = _write_mini_taxdump(tmp_path / "taxdump")
    tax = parse_taxdump(taxdump)
    _, kraken_path = _write_kraken_for_bench("bubble_strain_2", tmp_path)

    # Bench WITHOUT read metadata -> realized_truth_for_bench returns None & truth_sources is None
    built_empty = build(
        "bubble_strain_2",
        outdir=tmp_path / "bench_no_reads",
        kraken_output=kraken_path,
        colourings=["kraken2"],
    )
    bench_no_reads = built_empty.outdir
    for rel in ("reads/metadata.tsv", "ground_truth/read_to_genome.tsv", "reads/ground_truth/read_to_genome.tsv"):
        p = bench_no_reads / rel
        if p.exists():
            p.unlink()
    assert realized_truth_for_bench(bench_no_reads, taxonomy=tax) is None

    # Explicit missing read_to_genome raises FileNotFoundError
    with pytest.raises(FileNotFoundError):
        realized_truth_for_bench(bench_no_reads, read_to_genome=tmp_path / "missing.tsv", taxonomy=tax)

    # Bench WITH reads/metadata.tsv & ground_truth/taxon_values.tsv
    built = build(
        "bubble_strain_2",
        outdir=tmp_path / "bench_with_reads",
        kraken_output=kraken_path,
        colourings=["kraken2"],
    )
    bench = built.outdir
    (bench / "reads").mkdir(exist_ok=True)
    (bench / "reads" / "metadata.tsv").write_text(
        "read_id\tgenome_id\tsample_id\tambiguous\n"
        "r1\tgA\ts1\t0\n"
        "r2\tgA\ts1\t0\n"
        "r3\tgA\ts1\t0\n"
        "r4\tgB\ts1\t0\n",
        encoding="utf-8",
    )
    (bench / "ground_truth").mkdir(exist_ok=True)
    (bench / "ground_truth" / "taxon_values.tsv").write_text(
        "genome_id\ttaxid\n"
        "gA\t562\n"
        "gB\t573\n",
        encoding="utf-8",
    )

    # Explicit missing nodes_dmp raises FileNotFoundError
    with pytest.raises(FileNotFoundError):
        realized_truth_for_bench(bench, nodes_dmp=tmp_path / "no_nodes.dmp")

    real_genus = realized_truth_for_bench(bench, taxonomy=tax, rank="genus")
    assert real_genus is not None
    assert real_genus.source == "realized"
    assert real_genus.rank == "genus"
    assert real_genus.origin == "reads/metadata.tsv"
    assert real_genus.total_fragments == 4
    assert real_genus.abundances == {561: pytest.approx(0.75), 570: pytest.approx(0.25)}

    real_via_nodes = realized_truth_for_bench(bench, nodes_dmp=taxdump / "nodes.dmp", rank="genus")
    assert real_via_nodes is not None
    assert real_via_nodes.abundances == {561: pytest.approx(0.75), 570: pytest.approx(0.25)}

    real_exact = realized_truth_for_bench(bench, taxonomy=tax, rank=None)
    assert real_exact is not None
    assert real_exact.rank == ""
    assert real_exact.abundances == {562: pytest.approx(0.75), 573: pytest.approx(0.25)}

    # Explicit read_to_genome without genome_to_taxid raises ValueError
    (bench_no_reads / "reads").mkdir(exist_ok=True)
    r2g_only = bench_no_reads / "reads" / "metadata.tsv"
    r2g_only.write_text("read_id\tgenome_id\tsample_id\tambiguous\nr1\tgA\ts1\t0\n", encoding="utf-8")
    for rel in ("ground_truth/taxon_values.tsv", "ground_truth/metadata.tsv", "metadata.tsv"):
        p = bench_no_reads / rel
        if p.exists():
            p.unlink()
    with pytest.raises(ValueError):
        realized_truth_for_bench(bench_no_reads, read_to_genome=r2g_only, taxonomy=tax)

    report = compare_bench_against_kraken2(
        bench,
        tax,
        kraken_output=kraken_path,
        workdir=tmp_path / "work",
        resolvers=("hard",),
        colouring_sets=(("kraken2",),),
        rank="genus",
    )
    assert report["truth_sources"] == {
        "realized": {
            "source": "realized",
            "rank": "genus",
            "origin": "reads/metadata.tsv",
            "total_fragments": 4,
            "ambiguous_skipped": 0,
        }
    }
    for row in report["rows"]:
        scores = row["realized_profile_scores"]
        assert scores["truth_source"] == "realized"
        assert scores["truth_rank"] == "genus"
        assert scores["truth_origin"] == "reads/metadata.tsv"
        assert "l1" in scores and "jaccard" in scores

    md = format_markdown_table(report)
    assert "Profiling truth source (`realized`): `reads/metadata.tsv`" in md


@pytest.mark.mandatory
def test_realized_truth_discovery_work_metadata_and_edge_cases(tmp_path: Path):
    """#1377 B1/N3/M16-M26: work/metadata.tsv, read_to_genome fallbacks, rank rollup, and Markdown counts."""
    from metamalevich.compare import (
        _roll_profile_fractions,
        compare_bench_against_kraken2,
        format_markdown_table,
        realized_truth_for_bench,
    )
    from metametro.bench.build import build

    taxdump = _write_mini_taxdump(tmp_path / "taxdump")
    tax = parse_taxdump(taxdump)
    _, kraken_path = _write_kraken_for_bench("bubble_strain_2", tmp_path)

    # 1. B1: work/metadata.tsv (NCBI-pipeline layout such as phage_10) with ambiguous=yes
    built = build(
        "bubble_strain_2",
        outdir=tmp_path / "bench_work_meta",
        kraken_output=kraken_path,
        colourings=["kraken2"],
    )
    bench = built.outdir
    for rel in ("reads/metadata.tsv", "ground_truth/read_to_genome.tsv", "reads/ground_truth/read_to_genome.tsv"):
        p = bench / rel
        if p.exists():
            p.unlink()
    (bench / "work").mkdir(exist_ok=True)
    (bench / "work" / "metadata.tsv").write_text(
        "read_id\tgenome_id\tsample_id\tambiguous\n"
        "r1\tgA\ts1\tno\n"
        "r2\tgA\ts1\tno\n"
        "r3\tgA\ts1\tno\n"
        "r4\tgB\ts1\tno\n"
        "r5\tgA\ts1\tyes\n",
        encoding="utf-8",
    )
    (bench / "ground_truth").mkdir(exist_ok=True)
    (bench / "ground_truth" / "taxon_values.tsv").write_text(
        "genome_id\ttaxid\n"
        "gA\t562\n"
        "gB\t573\n",
        encoding="utf-8",
    )

    # N3: rank specified without taxonomy or nodes_dmp raises ValueError
    with pytest.raises(ValueError, match="rank rollup requires"):
        realized_truth_for_bench(bench, rank="genus")

    real_work = realized_truth_for_bench(bench, taxonomy=tax, rank="species")
    assert real_work is not None
    assert real_work.origin == "work/metadata.tsv"
    assert real_work.total_fragments == 4
    assert real_work.ambiguous_skipped == 1
    assert real_work.abundances == {562: pytest.approx(0.75), 573: pytest.approx(0.25)}

    # compare_bench_against_kraken2 with rank="species" uses species rank (kills M20) and exact scores (kills M19)
    report_sp = compare_bench_against_kraken2(
        bench,
        tax,
        kraken_output=kraken_path,
        workdir=tmp_path / "work_sp",
        resolvers=("hard",),
        colouring_sets=(("kraken2",),),
        rank="species",
    )
    assert report_sp["truth_sources"]["realized"] == {
        "source": "realized",
        "rank": "species",
        "origin": "work/metadata.tsv",
        "total_fragments": 4,
        "ambiguous_skipped": 1,
    }
    for row in report_sp["rows"]:
        assert row["realized_profile_scores"]["truth_rank"] == "species"
    # M16: Markdown line distinguishes total_fragments (4) and ambiguous_skipped (1)
    md = format_markdown_table(report_sp)
    assert "Profiling truth source (`realized`): `work/metadata.tsv` (rank `species`, 4 fragments, 1 ambiguous skipped)." in md

    # Compare rank="genus" rolls predicted profile to genus and changes realized L1 vs unrolled species (kills M19)
    report_ge = compare_bench_against_kraken2(
        bench,
        tax,
        kraken_output=kraken_path,
        workdir=tmp_path / "work_ge",
        resolvers=("hard",),
        colouring_sets=(("kraken2",),),
        rank="genus",
    )
    assert report_ge["truth_sources"]["realized"]["rank"] == "genus"
    base_ge = next(r for r in report_ge["rows"] if r["is_baseline"])
    expected_pred_ge = _roll_profile_fractions(base_ge["profile_fractions"], tax, "genus")
    from metametro.bench.scoring import score_profiling
    real_ge = realized_truth_for_bench(bench, taxonomy=tax, rank="genus")
    expected_scores = score_profiling(expected_pred_ge, real_ge, truth_source="realized")
    assert base_ge["realized_profile_scores"]["l1"] == pytest.approx(expected_scores["l1"])
    assert base_ge["realized_profile_scores"]["jaccard"] == pytest.approx(expected_scores["jaccard"])
    # Unrolled species profile has 0 overlap with genus taxids (561, 570) -> L1 == 2.0 != rolled L1
    raw_species_l1 = score_profiling({int(k): float(v) for k, v in base_ge["profile_fractions"].items()}, real_ge)["l1"]
    assert base_ge["realized_profile_scores"]["l1"] < raw_species_l1

    # 2. M17 & M18: auto-discovery of ground_truth/read_to_genome.tsv and reads/ground_truth/read_to_genome.tsv
    (bench / "work" / "metadata.tsv").unlink()
    gt_r2g = bench / "ground_truth" / "read_to_genome.tsv"
    gt_r2g.write_text("read_id\tgenome_id\tsample_id\tambiguous\nr1\tgA\ts1\tno\n", encoding="utf-8")
    real_gt = realized_truth_for_bench(bench, taxonomy=tax, rank="species")
    assert real_gt is not None and real_gt.origin == "ground_truth/read_to_genome.tsv"

    gt_r2g.unlink()
    (bench / "reads" / "ground_truth").mkdir(parents=True, exist_ok=True)
    rg_r2g = bench / "reads" / "ground_truth" / "read_to_genome.tsv"
    rg_r2g.write_text("read_id\tgenome_id\tsample_id\tambiguous\nr1\tgB\ts1\tno\n", encoding="utf-8")
    real_rg = realized_truth_for_bench(bench, taxonomy=tax, rank="species")
    assert real_rg is not None and real_rg.origin == "reads/ground_truth/read_to_genome.tsv"

    # 3. M25 & M26: _roll_profile_fractions maps missing ancestor to 0 and drops non-positive fractions
    rolled = _roll_profile_fractions({"562": 0.6, "1": 0.4, "573": 0.0, "564": -0.1}, tax, "genus")
    assert rolled == {561: pytest.approx(0.6), 0: pytest.approx(0.4)}
