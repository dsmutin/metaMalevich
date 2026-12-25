"""Mandatory: solve reads a MetaMetro benchbuild graph and does not score truth."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from metamalevich.cli import main
from metamalevich.solve import solve_benches
from metamalevich.taxonomy import parse_taxdump

pytestmark = pytest.mark.mandatory

# Tiny NCBI-shaped taxonomy: root > Bacteria > clade > Enterobacteriaceae >
# Escherichia > E. coli > K-12. Only for these tests.
_NODES = [
    (1, 1, "no rank"),
    (2, 1, "superkingdom"),
    (1236, 2, "clade"),
    (543, 1236, "family"),
    (561, 543, "genus"),
    (562, 561, "species"),
    (83333, 562, "strain"),
]
_NAMES = [
    (1, "root", "scientific name"),
    (2, "Bacteria", "scientific name"),
    (2, "eubacteria", "genbank common name"),
    (1236, "Gammaproteobacteria-like clade", "scientific name"),
    (543, "Enterobacteriaceae", "scientific name"),
    (561, "Escherichia", "scientific name"),
    (562, "Escherichia coli", "scientific name"),
    (83333, "Escherichia coli K-12", "scientific name"),
]
# bubble_strain_2 CFA node ids are S, A, B, T. T stays unclassified.
_BUBBLE_KRAKEN = "C\tS\t562\t100\t562:20\nC\tA\t562\t100\t562:20\nC\tB\t561\t100\t561:20\nU\tT\t0\t100\t0:20\n"


@pytest.fixture
def taxdump(tmp_path: Path) -> Path:
    directory = tmp_path / "taxdump_test"
    directory.mkdir()
    (directory / "nodes.dmp").write_text(
        "".join(f"{taxon}\t|\t{parent}\t|\t{rank}\t|\t\t|\n" for taxon, parent, rank in _NODES),
        encoding="utf-8",
    )
    (directory / "names.dmp").write_text(
        "".join(f"{taxon}\t|\t{name}\t|\t\t|\t{kind}\t|\n" for taxon, name, kind in _NAMES),
        encoding="utf-8",
    )
    return directory


@pytest.fixture
def bubble_kraken(tmp_path: Path) -> Path:
    path = tmp_path / "bubble_kraken.tsv"
    path.write_text(_BUBBLE_KRAKEN, encoding="utf-8")
    return path


def test_parse_taxdump_links_ranks_and_names(taxdump: Path) -> None:
    """nodes.dmp gives parents and Kraken rank codes; names.dmp gives scientific names."""
    taxonomy = parse_taxdump(taxdump)
    assert taxonomy.version == "taxdump_test"
    assert taxonomy.parent(1) is None
    assert taxonomy.parent(562) == 561
    assert taxonomy.name(2) == "Bacteria"
    assert taxonomy.name(562) == "Escherichia coli"
    assert [taxonomy.rank(t) for t in (1, 2, 1236, 543, 561, 562, 83333)] == [
        "R", "D", "D1", "F", "G", "S", "S1"
    ]
    assert taxonomy.ancestor_at_rank(83333, "S") == 562
    assert taxonomy.ancestor_at_rank(83333, "G") == 561
    assert taxonomy.lca([83333, 561]) == 561


def test_parse_taxdump_stops_without_names(tmp_path: Path, taxdump: Path) -> None:
    (taxdump / "names.dmp").unlink()
    with pytest.raises(FileNotFoundError, match="names.dmp"):
        parse_taxdump(taxdump)


def test_solve_bubble_reads_taxa_from_kraken2(
    tmp_path: Path, taxdump: Path, bubble_kraken: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The default layers include kraken2; only its taxon ids become resolver taxa."""
    _patch_gold(monkeypatch, {"S": "562", "A": "562", "B": "561", "T": "561,562"})
    summary = solve_benches(
        ["bubble_strain_2"], tmp_path / "work", kraken_output=bubble_kraken, taxdump=taxdump
    )
    assert summary["ok"] is True
    assert summary["status"] == "ok"
    assert summary["resolver"] == "genus_plurality"
    assert summary["colourings"] == ["kraken2", "composition_kmeans", "decaying"]
    assert summary["taxdump"] == "taxdump_test"
    assert summary["taxdump_source"] == "cli"
    row = summary["benches"][0]
    assert row["kraken2_input"] == "given"
    assert row["taxdump_source"] == "cli"
    assert "kraken_pin_index" not in row
    assert row["solved"] is True
    assert row["canonical_name"] == "bubble_strain_2"
    assert "kraken2" in row["namespaces"]
    assert row["n_taxa"] == 2
    assert row["n_coloured_unitigs"] > 0
    assert "ground_truth" not in row


def test_solve_without_a_taxonomic_layer_fails(tmp_path: Path, taxdump: Path, bubble_kraken: Path) -> None:
    with pytest.raises(ValueError, match="taxonomic colouring \\(kraken2, metax\\)"):
        solve_benches(
            ["bubble_strain_2"],
            tmp_path / "work",
            ["composition_kmeans", "decaying"],
            kraken_output=bubble_kraken,
            taxdump=taxdump,
        )


def test_solve_with_kraken_needs_taxdump(
    tmp_path: Path, bubble_kraken: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.delenv("TAXDUMP", raising=False)
    with pytest.raises(ValueError, match="TAXDUMP"):
        solve_benches(["bubble_strain_2"], tmp_path / "work", kraken_output=bubble_kraken)


def test_solve_stops_on_a_taxid_outside_taxdump(tmp_path: Path, taxdump: Path) -> None:
    kraken = tmp_path / "unknown.tsv"
    kraken.write_text("C\tS\t999999\t100\t999999:20\n", encoding="utf-8")
    with pytest.raises(ValueError, match="not in TAXDUMP"):
        solve_benches(["bubble_strain_2"], tmp_path / "work", kraken_output=kraken, taxdump=taxdump)


def test_solve_skips_a_bench_without_kraken_input(tmp_path: Path) -> None:
    """Until pinned kraken2 outputs exist, a bench without one is skipped with a reason."""
    summary = solve_benches(["bubble_strain_2", "synthetic_reads_2"], tmp_path / "work")
    assert summary["status"] == "skipped"
    assert summary["ok"] is True
    for row in summary["benches"]:
        assert row["build_status"] == "skipped"
        assert row["solved"] is False
        assert "kraken2" in row["skipped"]
        assert "MetaMetro pins no Kraken2 output" in row["skipped"]
        assert "#1163" not in row["skipped"]
    assert not (tmp_path / "work" / "bubble_strain_2").exists()


def test_cli_solve_skip_exits_zero(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    code = main(["solve", "--bench", "bubble_strain_2", "--workdir", str(tmp_path / "work")])
    summary = json.loads(capsys.readouterr().out)
    assert code == 0
    assert summary["status"] == "skipped"


def _phage_not_ready(monkeypatch: pytest.MonkeyPatch, genome_errors: list[str], program_errors: list[str]) -> None:
    """Make MetaMetro's phage preflight checks raise these errors. No network, no programs."""
    import importlib

    from metametro.errors import ContractError

    genomes = importlib.import_module("metametro.bench.genomes")
    catalog = importlib.import_module("metametro.bench.data.universal.catalog")

    def check_genomes(_bench, _genome_dir):
        if genome_errors:
            raise ContractError(genome_errors)

    def require_programs(_spec, _names):
        if program_errors:
            raise ContractError(program_errors)

    monkeypatch.setattr(genomes, "check_genomes", check_genomes)
    monkeypatch.setattr(catalog, "require_programs", require_programs)


_GENOME_ERRORS = [
    "phage_species_5_x10 is missing pinned genome FASTA under data/raw/genomes: T1 (NC_005833.1)",
    "fetch them with: metametro benchfetch phage_species_5_x10",
]
_PROGRAM_ERRORS = ["phage_species_5_x10 needs these programs on PATH before a build can start: megahit"]


def test_phage_10_contract_does_not_count_as_a_solve(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """phage_10 is phage_species_5_x10. Without an assembly the batch is incomplete."""
    _phage_not_ready(monkeypatch, _GENOME_ERRORS, _PROGRAM_ERRORS)
    summary = solve_benches(["phage_10"], tmp_path / "work")
    assert summary["ok"] is False
    assert summary["status"] == "incomplete"
    row = summary["benches"][0]
    assert row["canonical_name"] == "phage_species_5_x10"
    assert row["build_status"] == "contract"
    assert row["solved"] is False


def test_phage_missing_comes_from_metametro_errors(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The missing list is what MetaMetro raised: genomes with the fetch command, then programs."""
    _phage_not_ready(monkeypatch, _GENOME_ERRORS, _PROGRAM_ERRORS)
    row = solve_benches(["phage_10"], tmp_path / "work")["benches"][0]
    assert row["missing"] == _GENOME_ERRORS + _PROGRAM_ERRORS


def test_phage_missing_genomes_name_benchfetch(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """MetaMetro's real genome check on an empty checkout names the benchfetch command."""
    import importlib

    paths = importlib.import_module("metametro.bench.paths")
    monkeypatch.setattr(paths, "repo_root", lambda: tmp_path / "empty_checkout")
    row = solve_benches(["phage_10"], tmp_path / "work")["benches"][0]
    assert row["build_status"] == "contract"
    assert any("metametro benchfetch phage_species_5_x10" in error for error in row["missing"])


def _kraken_pin(monkeypatch: pytest.MonkeyPatch, present: bool) -> None:
    """Make MetaMetro report a Kraken2 pin (or none) for every bench."""
    import importlib

    module = importlib.import_module("metametro.bench.kraken_pin")
    monkeypatch.setattr(
        module, "kraken_pin", lambda _bench, **_kw: (Path("nodes.kraken"), {}) if present else None
    )


def test_phage_10_has_a_metametro_kraken_pin() -> None:
    """MetaMetro v0.22.0 pins Kraken2 output for phage_10 only among these benches."""
    from metametro.bench.kraken_pin import kraken_pin

    assert kraken_pin("phage_10") is not None
    assert kraken_pin("bubble_strain_2") is None
    assert kraken_pin("synthetic_reads_2") is None


def test_pinned_phage_contract_is_not_skipped_for_kraken(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """With the pin, phage_10 is not a missing-kraken skip; unready, it stays a contract."""
    _phage_not_ready(monkeypatch, [], _PROGRAM_ERRORS)
    monkeypatch.delenv("TAXDUMP", raising=False)
    row = solve_benches(["phage_10"], tmp_path / "work")["benches"][0]
    assert row["build_status"] == "contract"
    assert row["kraken2_input"] == "metametro_pin"
    assert "skipped" not in row


def _stop_at_build(monkeypatch: pytest.MonkeyPatch) -> list[str]:
    """Replace MetaMetro build() so a test stops right before any assembly."""
    import importlib

    called: list[str] = []
    bench_build = importlib.import_module("metametro.bench.build")

    def build(name, **_kwargs):
        called.append(name)
        raise RuntimeError("stop before build")

    monkeypatch.setattr(bench_build, "build", build)
    return called


def test_pinned_taxdump_is_the_phage_10_taxonomy() -> None:
    """MetaMetro pins a trimmed TAXDUMP beside the phage_10 Kraken2 output (since v0.22.1)."""
    from metamalevich.solve import _pinned_taxonomy

    taxonomy = _pinned_taxonomy("phage_10")
    assert taxonomy.version == "k2_viral_20261022-phage_species_5_x10"
    assert taxonomy.name(10665) == "Tequatrovirus T4"
    assert taxonomy.rank(10665) == "S"


def test_ready_pinned_phage_uses_the_pinned_taxdump(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Without --taxdump or TAXDUMP, a ready phage_10 loads the pinned TAXDUMP before build."""
    _phage_not_ready(monkeypatch, [], [])
    monkeypatch.delenv("TAXDUMP", raising=False)
    loaded: list[str] = []
    real = __import__("metamalevich.solve", fromlist=["_pinned_taxonomy"])._pinned_taxonomy
    monkeypatch.setattr(
        "metamalevich.solve._pinned_taxonomy", lambda bench: loaded.append(bench) or real(bench)
    )
    called = _stop_at_build(monkeypatch)
    summary = solve_benches(["phage_10"], tmp_path / "work")
    assert summary["benches"][0]["build_status"] == "error"
    assert "stop before build" in summary["benches"][0]["error"]
    assert loaded == ["phage_species_5_x10"]
    assert called == ["phage_10"]


def test_explicit_taxdump_wins_over_the_pinned_one(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, taxdump: Path
) -> None:
    _phage_not_ready(monkeypatch, [], [])

    def no_pin(_bench):
        raise AssertionError("pinned TAXDUMP must not be read when --taxdump is given")

    monkeypatch.setattr("metamalevich.solve._pinned_taxonomy", no_pin)
    called = _stop_at_build(monkeypatch)
    summary = solve_benches(["phage_10"], tmp_path / "work", taxdump=taxdump)
    assert summary["benches"][0]["build_status"] == "error"
    assert "stop before build" in summary["benches"][0]["error"]
    assert called == ["phage_10"]


def _contract_build(monkeypatch: pytest.MonkeyPatch) -> None:
    """Replace MetaMetro build() by one that returns a contract without assembling."""
    import importlib
    from types import SimpleNamespace

    from metametro.bench.registry import resolve

    bench_build = importlib.import_module("metametro.bench.build")
    monkeypatch.setattr(
        bench_build,
        "build",
        lambda name, **_kw: SimpleNamespace(spec=resolve(name), status="contract", colourings=(), outdir=None),
    )


def test_explicit_kraken_disables_the_pin_without_taxdump(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, bubble_kraken: Path
) -> None:
    monkeypatch.delenv("TAXDUMP", raising=False)
    called = _stop_at_build(monkeypatch)
    with pytest.raises(
        ValueError,
        match=r"explicit --kraken-output/--kraken-db disables the MetaMetro pin for phage_species_5_x10; "
        r"pass --taxdump for your own index",
    ):
        solve_benches(["phage_10"], tmp_path / "work", kraken_output=bubble_kraken)
    assert called == []


def test_env_taxdump_beats_the_pin_and_is_recorded(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, taxdump: Path
) -> None:
    """$TAXDUMP wins over the pinned TAXDUMP; the row shows the pin index and the TAXDUMP source."""
    _phage_not_ready(monkeypatch, [], [])
    monkeypatch.setenv("TAXDUMP", str(taxdump))

    def no_pin(_bench):
        raise AssertionError("pinned TAXDUMP must not be read when TAXDUMP is set")

    monkeypatch.setattr("metamalevich.solve._pinned_taxonomy", no_pin)
    _contract_build(monkeypatch)
    summary = solve_benches(["phage_10"], tmp_path / "work")
    row = summary["benches"][0]
    assert row["kraken2_input"] == "metametro_pin"
    assert row["kraken_pin_index"] == "k2_viral_20261022"
    assert row["taxdump"] == "taxdump_test"
    assert row["taxdump_source"] == "env"
    assert summary["taxdump_source"] == "env"


def test_pinned_taxdump_is_recorded_on_the_row(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    _phage_not_ready(monkeypatch, [], [])
    monkeypatch.delenv("TAXDUMP", raising=False)
    _contract_build(monkeypatch)
    row = solve_benches(["phage_10"], tmp_path / "work")["benches"][0]
    assert row["kraken_pin_index"] == "k2_viral_20261022"
    assert row["taxdump"] == "k2_viral_20261022-phage_species_5_x10"
    assert row["taxdump_source"] == "pin"


def test_pin_without_a_taxdump_is_a_row_error(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """If MetaMetro pinned no TAXDUMP and none is given, that bench errors before build."""
    import importlib

    _phage_not_ready(monkeypatch, [], [])
    monkeypatch.delenv("TAXDUMP", raising=False)
    module = importlib.import_module("metametro.bench.kraken_pin")
    monkeypatch.setattr(module, "pinned_taxdump", lambda _bench, **_kw: None)
    called = _stop_at_build(monkeypatch)
    summary = solve_benches(["phage_10"], tmp_path / "work")
    row = summary["benches"][0]
    assert row["build_status"] == "error"
    assert "pins no TAXDUMP" in row["error"]
    assert summary["ok"] is False
    assert called == []


def test_broken_pin_fails_only_its_bench(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, taxdump: Path, bubble_kraken: Path
) -> None:
    """A pin that MetaMetro rejects gives an error row; the other benches keep their rows."""
    import importlib

    from metametro.errors import ContractError

    module = importlib.import_module("metametro.bench.kraken_pin")
    real = module.kraken_pin

    def kraken_pin(bench, **kw):
        if bench in ("phage_10", "phage_species_5_x10"):
            raise ContractError(["nodes.kraken does not have the SHA-256 pinned in kraken2.yaml"])
        return real(bench, **kw)

    monkeypatch.setattr(module, "kraken_pin", kraken_pin)
    summary = solve_benches(["bubble_strain_2", "phage_10", "synthetic_reads_2"], tmp_path / "work")
    bubble, phage, synthetic = summary["benches"]
    assert phage["build_status"] == "error"
    assert "SHA-256" in phage["error"]
    assert bubble["build_status"] == "skipped"
    assert synthetic["build_status"] == "skipped"
    assert summary["ok"] is False
    assert summary["status"] == "incomplete"


def test_ready_phage_without_any_kraken_input_is_skipped(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Without a pin or a given input, a ready phage bench is skipped, not assembled."""
    _phage_not_ready(monkeypatch, [], [])
    _kraken_pin(monkeypatch, False)
    row = solve_benches(["phage_10"], tmp_path / "work")["benches"][0]
    assert row["build_status"] == "skipped"
    assert "MetaMetro pins no Kraken2 output" in row["skipped"]
    assert "missing" not in row
    assert not (tmp_path / "work" / "phage_species_5_x10").exists()


def test_inprocess_bench_with_a_pin_is_built(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, taxdump: Path
) -> None:
    """A pin is a kraken2 input: the bench is built instead of skipped."""
    _kraken_pin(monkeypatch, True)
    built = []
    import importlib

    bench_build = importlib.import_module("metametro.bench.build")

    def build(name, **kwargs):
        built.append(name)
        raise RuntimeError("stop after the skip decision")

    monkeypatch.setattr(bench_build, "build", build)
    summary = solve_benches(["bubble_strain_2"], tmp_path / "work", taxdump=taxdump)
    assert summary["benches"][0]["build_status"] == "error"
    assert "stop after the skip decision" in summary["benches"][0]["error"]
    assert built == ["bubble_strain_2"]


def test_inprocess_solve_stands_beside_a_phage_contract(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, taxdump: Path, bubble_kraken: Path
) -> None:
    """A built in-process graph is solved while phage_10 stays a contract; the batch is not ok."""
    _phage_not_ready(monkeypatch, _GENOME_ERRORS, [])
    _patch_gold(monkeypatch, {"S": "562", "A": "562", "B": "561", "T": "561,562"})
    summary = solve_benches(
        ["bubble_strain_2", "phage_10"],
        tmp_path / "work",
        kraken_output=bubble_kraken,
        taxdump=taxdump,
    )
    assert summary["ok"] is False
    assert summary["status"] == "incomplete"
    built, phage = summary["benches"]
    assert built["solved"] is True
    assert phage["canonical_name"] == "phage_species_5_x10"
    assert phage["build_status"] == "contract"
    assert phage["solved"] is False
    assert phage["missing"] == _GENOME_ERRORS


def test_skipped_benches_do_not_mask_a_phage_contract(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """The CI call without MEGAHIT: two skipped benches and a phage contract is not ok, exit 1."""
    _phage_not_ready(monkeypatch, [], _PROGRAM_ERRORS)
    monkeypatch.delenv("TAXDUMP", raising=False)
    code = main(
        [
            "solve",
            "--bench", "bubble_strain_2",
            "--bench", "synthetic_reads_2",
            "--bench", "phage_10",
            "--workdir", str(tmp_path / "work"),
        ]
    )
    summary = json.loads(capsys.readouterr().out)
    assert code == 1
    assert summary["ok"] is False
    assert summary["status"] == "incomplete"
    assert [row["build_status"] for row in summary["benches"]] == ["skipped", "skipped", "contract"]


def _patch_gold(
    monkeypatch: pytest.MonkeyPatch, nodes: dict[str, str] | None, extra_values: tuple[str, ...] = ()
) -> None:
    """After MetaMetro builds, replace (or drop) the bench gold. Test-only gold."""
    import importlib

    bench_build = importlib.import_module("metametro.bench.build")
    ground_truth = importlib.import_module("metametro.bench.ground_truth")
    registry = importlib.import_module("metametro.bench.registry")
    tables = importlib.import_module("metametro.tables")

    real = bench_build.build

    def build(name, **kwargs):
        result = real(name, **kwargs)
        if result.status != "built":
            return result
        outdir = Path(result.outdir)
        gold = outdir / "ground_truth"
        if nodes is None:
            for path in gold.glob("taxon_*.tsv"):
                path.unlink()
        else:
            (gold / "taxon_nodes.tsv").write_text(
                "node_id\ttaxon\n" + "".join(f"{node}\t{value}\n" for node, value in nodes.items()),
                encoding="utf-8",
            )
            (gold / "taxon_edges.tsv").write_text("edge_id\ttaxon\n", encoding="utf-8")
            # MetaMetro >= 0.23 lists the gold vocabulary in taxon_values.tsv.
            values = sorted({value for labels in nodes.values() for value in labels.split(",")})
            values += list(extra_values)
            (gold / "taxon_values.tsv").write_text(
                "taxon\n" + "".join(f"{value}\n" for value in values), encoding="utf-8"
            )
        # MetaMetro >= 0.25 verifies gold.sha256 and manifest gold_sha256 on load.
        if hasattr(ground_truth, "write_gold_digest"):
            digest = ground_truth.write_gold_digest(outdir)
            manifest_path = outdir / "manifest.yaml"
            if manifest_path.is_file():
                manifest = tables.read_yaml(manifest_path) or {}
                manifest["gold_sha256"] = digest
                tables.write_yaml(manifest_path, manifest)
        return result

    monkeypatch.setattr(bench_build, "build", build)
    if hasattr(registry, "canonical_gold"):
        monkeypatch.setattr(registry, "canonical_gold", lambda _name: None)


@pytest.mark.parametrize(
    "resolver",
    ["genus_plurality", "gated_neighbour", "probability_sum", "hard", "path_consensus"],
)
def test_solve_runs_the_chosen_resolver(
    tmp_path: Path, taxdump: Path, bubble_kraken: Path, monkeypatch: pytest.MonkeyPatch, resolver: str
) -> None:
    _patch_gold(monkeypatch, {"S": "562", "A": "562", "B": "561", "T": "561,562"})
    summary = solve_benches(
        ["bubble_strain_2"], tmp_path / "work", kraken_output=bubble_kraken, taxdump=taxdump, resolver=resolver
    )
    assert summary["resolver"] == resolver
    assert summary["benches"][0]["solved"] is True
    profile = tmp_path / "work" / "solve" / "bubble_strain_2" / "profile.tsv"
    resolvers = {line.split("\t")[4] for line in profile.read_text(encoding="utf-8").splitlines()[1:]}
    assert resolvers == {resolver}


def test_solve_rejects_an_unknown_resolver(tmp_path: Path, taxdump: Path, bubble_kraken: Path) -> None:
    with pytest.raises(ValueError, match="unknown resolver"):
        solve_benches(
            ["bubble_strain_2"], tmp_path / "work", kraken_output=bubble_kraken, taxdump=taxdump, resolver="lca"
        )


def test_solve_writes_assignments_and_a_length_weighted_profile(
    tmp_path: Path, taxdump: Path, bubble_kraken: Path
) -> None:
    """bubble_strain_2: S (8 bp) and A (6 bp) are 562, B (6 bp) is 561, T (8 bp) is unclassified."""
    summary = solve_benches(["bubble_strain_2"], tmp_path / "work", kraken_output=bubble_kraken, taxdump=taxdump)
    row = summary["benches"][0]
    out = tmp_path / "work" / "solve" / "bubble_strain_2"
    assert row["assignments"] == str(out / "assignments.tsv")
    lines = (out / "assignments.tsv").read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == ["unitig_id", "length", "taxon_id", "name", "rank", "probability", "distribution"]
    by_taxon = sorted(line.split("\t")[2] for line in lines[1:])
    assert by_taxon == ["0", "561", "562", "562"]
    profile_lines = (out / "profile.tsv").read_text(encoding="utf-8").splitlines()
    assert profile_lines[0].split("\t") == ["taxon_id", "name", "rank", "fraction", "resolver"]
    assert {line.split("\t")[4] for line in profile_lines[1:]} == {"genus_plurality"}
    profile = {
        line.split("\t")[0]: float(line.split("\t")[3])
        for line in profile_lines[1:]
    }
    assert profile == pytest.approx({"562": 14 / 28, "561": 6 / 28, "0": 8 / 28}, rel=1e-5)
    assert row["profile_fractions"] == pytest.approx({"562": 0.5, "561": 6 / 28, "0": 8 / 28})


def test_bubble_gold_names_give_null_metrics_with_a_reason(
    tmp_path: Path, taxdump: Path, bubble_kraken: Path
) -> None:
    """bubble gold is taxon_1/taxon_2, not taxon ids: metrics is null and solved is False (#1194)."""
    summary = solve_benches(["bubble_strain_2"], tmp_path / "work", kraken_output=bubble_kraken, taxdump=taxdump)
    row = summary["benches"][0]
    assert row["metrics"] is None
    assert row["solved"] is False
    assert summary["ok"] is False
    assert summary["status"] == "incomplete"
    assert "not NCBI taxon ids" in row["metrics_reason"]
    metrics_file = Path(row["metrics_path"])
    assert metrics_file == tmp_path / "work" / "solve" / "bubble_strain_2" / "metrics.json"
    saved = json.loads(metrics_file.read_text(encoding="utf-8"))
    assert saved["metrics"] is None
    assert saved["metrics_reason"] == row["metrics_reason"]


def test_missing_gold_gives_null_metrics_with_a_reason(
    tmp_path: Path, taxdump: Path, bubble_kraken: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _patch_gold(monkeypatch, None)
    summary = solve_benches(["bubble_strain_2"], tmp_path / "work", kraken_output=bubble_kraken, taxdump=taxdump)
    row = summary["benches"][0]
    assert row["metrics"] is None
    assert row["solved"] is False
    assert summary["ok"] is False
    assert "no gold taxon labels" in row["metrics_reason"]


def test_taxid_gold_is_scored(
    tmp_path: Path, taxdump: Path, bubble_kraken: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """With taxon-id gold, metrics compare the resolved argmax with each unitig's gold set."""
    _patch_gold(monkeypatch, {"S": "562", "A": "562", "B": "561", "T": "561,562"})
    summary = solve_benches(["bubble_strain_2"], tmp_path / "work", kraken_output=bubble_kraken, taxdump=taxdump)
    metrics = summary["benches"][0]["metrics"]
    assert metrics["n_labelled_unitigs"] == 4
    assert metrics["n_single_label_unitigs"] == 3
    assert metrics["primary_rank"] == "species"
    # S, A (E. coli on E. coli) and B (Escherichia on Escherichia) agree at genus;
    # T stays unclassified.
    assert metrics["genus"] == {
        "hits": 3,
        "n": 4,
        "value": pytest.approx(0.75),
        "resolved": 3,
        "precision": pytest.approx(1.0),
        "recall": pytest.approx(0.75),
        "f1": pytest.approx(6 / 7),
    }
    assert metrics["species"] == {
        "hits": 2,
        "n": 4,
        "value": pytest.approx(0.5),
        "resolved": 2,
        "precision": pytest.approx(1.0),
        "recall": pytest.approx(0.5),
        "f1": pytest.approx(2 / 3),
    }
    assert metrics["lineage"] == {"hits": 3, "n": 4, "value": pytest.approx(0.75)}
    assert metrics["lineage_descendant"] == {"hits": 0, "n": 4, "value": 0.0}
    assert metrics["lineage_above_genus"] == {"hits": 0, "n": 4, "value": 0.0}
    assert metrics["unresolved"] == {"hits": 1, "n": 4, "value": pytest.approx(0.25)}
    exact = metrics["exact"]
    assert exact["accuracy_any"] == pytest.approx(0.75)
    assert exact["accuracy"] == pytest.approx(1.0)
    assert exact["f1"] == pytest.approx(1.0)


def test_a_stale_gold_vocabulary_entry_does_not_null_the_metrics(
    tmp_path: Path, taxdump: Path, bubble_kraken: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """taxon_values.tsv lists a name no node carries; the node labels are taxon ids, so metrics run."""
    _patch_gold(monkeypatch, {"S": "562", "A": "562", "B": "561", "T": "561,562"}, extra_values=("taxon_stale",))
    summary = solve_benches(["bubble_strain_2"], tmp_path / "work", kraken_output=bubble_kraken, taxdump=taxdump)
    metrics = summary["benches"][0]["metrics"]
    assert metrics is not None
    assert metrics["n_labelled_unitigs"] == 4
    assert metrics["genus"]["hits"] == 3


def test_contract_row_records_a_null_taxdump_source(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """A contract with no TAXDUMP resolved carries taxdump and taxdump_source as null."""
    _phage_not_ready(monkeypatch, [], _PROGRAM_ERRORS)
    monkeypatch.delenv("TAXDUMP", raising=False)
    row = solve_benches(["phage_10"], tmp_path / "work")["benches"][0]
    assert row["build_status"] == "contract"
    assert row["taxdump"] is None
    assert row["taxdump_source"] is None


def test_contract_row_records_the_given_taxdump_source(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, taxdump: Path
) -> None:
    _phage_not_ready(monkeypatch, [], _PROGRAM_ERRORS)
    monkeypatch.setenv("TAXDUMP", str(taxdump))
    row = solve_benches(["phage_10"], tmp_path / "work")["benches"][0]
    assert row["build_status"] == "contract"
    assert row["taxdump"] == "taxdump_test"
    assert row["taxdump_source"] == "env"


def test_a_skipped_colouring_makes_the_solve_not_ok(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    taxdump: Path,
    bubble_kraken: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """A built bench that MetaMetro painted without a requested layer is not ok, exit 1."""
    _patch_gold(monkeypatch, {"S": "562", "A": "562", "B": "561", "T": "561,562"})
    import importlib
    from types import SimpleNamespace

    bench_build = importlib.import_module("metametro.bench.build")
    real = bench_build.build

    def build(name, **kwargs):
        result = real(name, **kwargs)
        kept = tuple(layer for layer in result.colourings if layer != "decaying")
        return SimpleNamespace(
            spec=result.spec, status=result.status, colourings=kept, outdir=result.outdir, identity=result.identity
        )

    monkeypatch.setattr(bench_build, "build", build)
    code = main(
        [
            "solve",
            "--bench",
            "bubble_strain_2",
            "--kraken-output",
            str(bubble_kraken),
            "--taxdump",
            str(taxdump),
            "--workdir",
            str(tmp_path / "work"),
        ]
    )
    summary = json.loads(capsys.readouterr().out)
    row = summary["benches"][0]
    assert row["build_status"] == "built"
    assert row["solved"] is True
    assert row["colourings_skipped"] == ["decaying"]
    assert summary["ok"] is False
    assert summary["status"] == "incomplete"
    assert code == 1


def _rank_taxonomy():
    """root > Bacteria > Enterobacteriaceae > Escherichia > E. coli > K-12, plus
    Shigella as a sibling genus and an unranked clade above the family."""
    from metamalevich.taxonomy import Taxon, Taxonomy

    rows = [
        (1, None, "R"),
        (2, 1, "D"),
        (1236, 2, "D1"),
        (1235, 1236, "C"),
        (543, 1235, "F"),
        (561, 543, "G"),
        (562, 561, "S"),
        (83333, 562, "S1"),
        (620, 543, "G"),
        (622, 620, "S"),
    ]
    records = [Taxon(taxon, parent, rank, str(taxon), "test", "t") for taxon, parent, rank in rows]
    return Taxonomy(records, source="test", version="t")


def test_solve_rank_setting_changes_the_primary_rank(
    tmp_path: Path, taxdump: Path, bubble_kraken: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The default primary rank is species. rank='genus' makes genus primary."""
    _patch_gold(monkeypatch, {"S": "562", "A": "562", "B": "561", "T": "561,562"})
    genus = solve_benches(
        ["bubble_strain_2"],
        tmp_path / "genus",
        kraken_output=bubble_kraken,
        taxdump=taxdump,
        rank="genus",
    )
    assert genus["rank"] == "genus"
    assert genus["benches"][0]["metrics"]["primary_rank"] == "genus"
    with pytest.raises(ValueError, match="unknown solve rank"):
        solve_benches(
            ["bubble_strain_2"],
            tmp_path / "bad",
            kraken_output=bubble_kraken,
            taxdump=taxdump,
            rank="order",
        )


def test_family_rank_counts_a_genus_call_as_a_family_hit() -> None:
    """A genus call rolls up to its family. The CLI rank choice includes family."""
    from metamalevich.cli import main
    from metamalevich.evaluate import rank_metrics

    metrics = rank_metrics({"u": 561}, {"u": {562}}, _rank_taxonomy(), primary_rank="family")
    assert metrics["primary_rank"] == "family"
    assert metrics["family"]["hits"] == 1
    assert metrics["species"]["hits"] == 0
    with pytest.raises(SystemExit):
        main(["solve", "--bench", "bubble_strain_2", "--rank", "order"])


def test_deepest_rank_scores_a_genus_call_at_genus() -> None:
    """A genus-only call supports genus, so --rank deepest can count it as a genus hit."""
    from metamalevich.evaluate import rank_metrics

    metrics = rank_metrics({"u": 561}, {"u": {562}}, _rank_taxonomy(), primary_rank="deepest")
    assert metrics["primary_rank"] == "deepest"
    assert metrics["deepest"]["hits"] == 1
    assert metrics["deepest"]["ranks"] == {"species": 0, "genus": 1, "family": 0, "unresolved": 0}
    assert metrics["species"]["hits"] == 0
    species = rank_metrics({"u": 561}, {"u": {562}}, _rank_taxonomy(), primary_rank="species")
    assert species["primary_rank"] == "species"
    assert species["species"]["hits"] == 0


def test_a_genus_call_is_not_a_species_hit() -> None:
    """Rolling to species does not treat a genus call as a species match."""
    from metamalevich.evaluate import rank_metrics

    metrics = rank_metrics({"u": 561}, {"u": {562}}, _rank_taxonomy())
    assert metrics["primary_rank"] == "species"
    assert metrics["genus"]["hits"] == 1
    assert metrics["species"]["hits"] == 0


def test_rank_metrics_roll_up_to_genus_and_species() -> None:
    from metamalevich.evaluate import rank_metrics

    taxonomy = _rank_taxonomy()
    gold = {
        "strain_call": {562},  # K-12 call rolls up to E. coli and Escherichia
        "genus_call": {562},  # Escherichia call: genus hit, no species, on the lineage
        "species_call": {83333},  # E. coli call on K-12 gold: species and genus hit
        "family_call": {562},  # above genus: unresolved, but an ancestor of gold
        "wrong_genus": {562},  # Shigella dysenteriae: none
        "no_call": {562},
    }
    calls = {
        "strain_call": 83333,
        "genus_call": 561,
        "species_call": 562,
        "family_call": 543,
        "wrong_genus": 622,
        "no_call": 0,
    }
    metrics = rank_metrics(calls, gold, taxonomy)
    assert metrics["primary_rank"] == "species"
    # Genus: resolved are the strain, genus, species and wrong-genus calls (4);
    # species: resolved are the strain, species and Shigella dysenteriae calls (3).
    assert metrics["genus"] == {
        "hits": 3,
        "n": 6,
        "value": pytest.approx(0.5),
        "resolved": 4,
        "precision": pytest.approx(0.75),
        "recall": pytest.approx(0.5),
        "f1": pytest.approx(0.6),
    }
    assert metrics["species"] == {
        "hits": 2,
        "n": 6,
        "value": pytest.approx(2 / 6),
        "resolved": 3,
        "precision": pytest.approx(2 / 3),
        "recall": pytest.approx(1 / 3),
        "f1": pytest.approx(4 / 9),
    }
    # Lineage: gold, a descendant, or an ancestor not above genus.
    # The family call is an ancestor of gold and stays out of lineage.
    assert metrics["lineage"] == {"hits": 3, "n": 6, "value": pytest.approx(0.5)}
    assert metrics["lineage_descendant"] == {"hits": 1, "n": 6, "value": pytest.approx(1 / 6)}
    assert metrics["lineage_above_genus"] == {"hits": 1, "n": 6, "value": pytest.approx(1 / 6)}
    assert metrics["unresolved"] == {"hits": 2, "n": 6, "value": pytest.approx(2 / 6)}


def test_a_known_call_off_the_gold_lineage_is_not_a_lineage_hit() -> None:
    from metamalevich.evaluate import rank_metrics

    taxonomy = _rank_taxonomy()
    # 561 is Escherichia, which is not on the Shigella gold lineage.
    # 999999 is not in the TAXDUMP.
    metrics = rank_metrics({"u": 561, "v": 999999}, {"u": {622}, "v": {562}}, taxonomy)
    assert metrics["unresolved"]["hits"] == 1
    assert metrics["lineage"]["hits"] == 0
    assert metrics["lineage_above_genus"]["hits"] == 0
    assert metrics["genus"]["hits"] == 0


def test_a_family_call_off_the_gold_lineage_is_not_above_genus_for_that_gold() -> None:
    """A family that is not an ancestor of gold is unresolved and is not a diagnostic hit."""
    from metamalevich.evaluate import rank_metrics
    from metamalevich.taxonomy import Taxon, Taxonomy

    rows = [
        (1, None, "R"),
        (10, 1, "F"),
        (11, 10, "G"),
        (12, 11, "S"),
        (20, 1, "F"),
        (21, 20, "G"),
        (22, 21, "S"),
    ]
    taxonomy = Taxonomy(
        [Taxon(taxon, parent, rank, str(taxon), "test", "t") for taxon, parent, rank in rows],
        source="test",
        version="t",
    )
    metrics = rank_metrics({"u": 10}, {"u": {22}}, taxonomy)
    assert metrics["lineage"]["hits"] == 0
    assert metrics["lineage_above_genus"]["hits"] == 0
    assert metrics["unresolved"]["hits"] == 1


def test_a_species_without_a_genus_is_a_lineage_hit_on_its_strain() -> None:
    """A species call is not above genus just because that branch has no genus rank."""
    from metamalevich.evaluate import rank_metrics
    from metamalevich.taxonomy import Taxon, Taxonomy

    rows = [
        (1, None, "R"),
        (543, 1, "F"),
        (900, 543, "S"),
        (901, 900, "S1"),
    ]
    taxonomy = Taxonomy(
        [Taxon(taxon, parent, rank, str(taxon), "test", "t") for taxon, parent, rank in rows],
        source="test",
        version="t",
    )
    metrics = rank_metrics({"u": 900}, {"u": {901}}, taxonomy)
    assert metrics["lineage"]["hits"] == 1
    assert metrics["lineage_above_genus"]["hits"] == 0


def test_a_descendant_hit_is_not_also_counted_above_genus() -> None:
    """A family call can descend from one gold label and sit above another.
    The lineage hit is kept, and the above-genus diagnostic stays off."""
    from metamalevich.evaluate import rank_metrics

    metrics = rank_metrics({"u": 543}, {"u": {2, 562}}, _rank_taxonomy())
    assert metrics["lineage"]["hits"] == 1
    assert metrics["lineage_descendant"]["hits"] == 1
    assert metrics["lineage_above_genus"]["hits"] == 0


def test_solve_builds_the_default_colouring_set_and_records_identities(
    tmp_path: Path, taxdump: Path, bubble_kraken: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """build() gets colourings=None; the row has the built and the canonical identity."""
    import importlib
    import importlib.metadata

    from metametro.bench import canonical_identity

    bench_build = importlib.import_module("metametro.bench.build")
    real = bench_build.build
    seen: list[object] = []

    def build(name, **kwargs):
        seen.append(kwargs.get("colourings", "absent"))
        return real(name, **kwargs)

    monkeypatch.setattr(bench_build, "build", build)
    row = solve_benches(
        ["bubble_strain_2"], tmp_path / "work", kraken_output=bubble_kraken, taxdump=taxdump
    )["benches"][0]
    assert seen == [None]
    assert row["build_options"]["colourings"] is None
    assert row["identity_canonical"] == canonical_identity("bubble_strain_2")
    built = (tmp_path / "work" / "bubble_strain_2" / "identity.sha256").read_text(encoding="utf-8").split()[0]
    assert row["identity_as_built"] == built
    # An explicit Kraken2 output changes the graph, so it differs from the default build.
    assert row["identity_match"] is (built == row["identity_canonical"])
    assert row["identity_match"] is False
    assert row["build_options"]["execute"] is False
    assert row["metametro_version"] == importlib.metadata.version("metametro")
    assert "kraken2" in row["colourings"]


def test_contract_row_carries_the_canonical_identity(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    from metametro.bench import canonical_identity

    _phage_not_ready(monkeypatch, [], _PROGRAM_ERRORS)
    row = solve_benches(["phage_10"], tmp_path / "work")["benches"][0]
    assert row["build_status"] == "contract"
    assert row["identity_canonical"] == canonical_identity("phage_species_5_x10")
    assert "identity_as_built" not in row


def test_a_descendant_call_is_a_lineage_hit_counted_as_descendant() -> None:
    """A strain call on species gold is on the lineage and counted in lineage_descendant;
    a sibling species is neither."""
    from metamalevich.evaluate import rank_metrics

    taxonomy = _rank_taxonomy()
    metrics = rank_metrics(
        {"strain": 83333, "same": 562, "sibling": 622},
        {"strain": {562}, "same": {562}, "sibling": {562}},
        taxonomy,
    )
    assert metrics["lineage"]["hits"] == 2
    assert metrics["lineage_descendant"] == {"hits": 1, "n": 3, "value": pytest.approx(1 / 3)}


def test_a_gold_call_above_genus_is_still_a_lineage_hit() -> None:
    """Calling the gold taxon itself is a lineage hit even when that taxon has no genus."""
    from metamalevich.evaluate import rank_metrics

    metrics = rank_metrics({"u": 543}, {"u": {543}}, _rank_taxonomy())
    assert metrics["lineage"]["hits"] == 1
    assert metrics["lineage_above_genus"]["hits"] == 0
    assert metrics["unresolved"]["hits"] == 1


def test_root_and_class_calls_are_not_lineage_hits() -> None:
    """A call on the root or on a class above gold is counted in
    lineage_above_genus and as unresolved. It is not a lineage hit."""
    from metamalevich.evaluate import rank_metrics

    taxonomy = _rank_taxonomy()
    metrics = rank_metrics(
        {"root": 1, "class": 1235, "genus": 561},
        {"root": {562}, "class": {562}, "genus": {562}},
        taxonomy,
    )
    assert metrics["lineage"]["hits"] == 1
    assert metrics["lineage_above_genus"] == {"hits": 2, "n": 3, "value": pytest.approx(2 / 3)}
    assert metrics["unresolved"]["hits"] == 2
    assert metrics["genus"]["hits"] == 1


def test_rank_precision_has_no_value_without_resolved_calls() -> None:
    """With no call at or below a rank, precision and F1 are null, recall is 0."""
    from metamalevich.evaluate import rank_metrics

    metrics = rank_metrics({"u": 0, "v": 543}, {"u": {562}, "v": {562}}, _rank_taxonomy())
    for rank in ("genus", "species"):
        assert metrics[rank]["resolved"] == 0
        assert metrics[rank]["precision"] is None
        assert metrics[rank]["recall"] == 0.0
        assert metrics[rank]["f1"] is None


def test_rank_metrics_hit_any_of_several_gold_taxa() -> None:
    """A unitig with E. coli and Shigella dysenteriae gold is a genus hit for a Shigella call."""
    from metamalevich.evaluate import rank_metrics

    metrics = rank_metrics({"u": 620}, {"u": {562, 622}}, _rank_taxonomy())
    assert metrics["genus"]["hits"] == 1
    assert metrics["lineage"]["hits"] == 1
    assert metrics["species"]["hits"] == 0


def test_unlabelled_unitigs_are_not_in_the_metric_denominator(
    tmp_path: Path, taxdump: Path, bubble_kraken: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """T carries no gold label, so n is 3 of the 4 unitigs."""
    _patch_gold(monkeypatch, {"S": "562", "A": "562", "B": "561"})
    row = solve_benches(["bubble_strain_2"], tmp_path / "work", kraken_output=bubble_kraken, taxdump=taxdump)[
        "benches"
    ][0]
    assert row["n_unitigs"] == 4
    metrics = row["metrics"]
    assert metrics["n_labelled_unitigs"] == 3
    assert metrics["genus"]["n"] == 3
    assert metrics["unresolved"] == {"hits": 0, "n": 3, "value": 0.0}


def test_build_options_record_the_execute_flag_used(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """A phage bench whose MetaMetro checks pass is built with execute=True, and the row says so."""
    import importlib
    from types import SimpleNamespace

    from metametro.bench.registry import resolve as resolve_bench

    _phage_not_ready(monkeypatch, [], [])
    seen: list[bool] = []

    def build(name, **kwargs):
        seen.append(kwargs["execute"])
        return SimpleNamespace(spec=resolve_bench(name), status="contract", colourings=(), outdir=None, identity="x")

    monkeypatch.setattr(importlib.import_module("metametro.bench.build"), "build", build)
    row = solve_benches(["phage_10"], tmp_path / "work")["benches"][0]
    assert seen == [True]
    assert row["build_options"] == {"colourings": None, "execute": True}
    assert "identity_match" not in row


def test_a_selected_colouring_that_cannot_run_is_an_error_row(
    tmp_path: Path,
    taxdump: Path,
    bubble_kraken: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """#199: --colouring builds the requested set, so kaiju without its input fails that bench with MetaMetro's reason."""
    code = main(
        [
            "solve",
            "--bench",
            "bubble_strain_2",
            "--colouring",
            "kraken2",
            "--colouring",
            "kaiju",
            "--kraken-output",
            str(bubble_kraken),
            "--taxdump",
            str(taxdump),
            "--workdir",
            str(tmp_path / "work"),
        ]
    )
    summary = json.loads(capsys.readouterr().out)
    row = summary["benches"][0]
    assert row["build_status"] == "error"
    assert "kaiju" in row["error"]
    assert summary["ok"] is False
    assert code == 1


def test_a_colouring_outside_the_default_set_is_built_when_requested(
    tmp_path: Path,
    taxdump: Path,
    bubble_kraken: Path,
) -> None:
    """#199: coverage is not in MetaMetro's default set, but --colouring kraken2 --colouring coverage builds it."""
    work = tmp_path / "work"
    summary = solve_benches(
        ["bubble_strain_2"],
        work,
        ("kraken2", "coverage"),
        kraken_output=bubble_kraken,
        taxdump=taxdump,
    )
    row = summary["benches"][0]
    assert row["build_status"] == "built"
    assert row["build_options"]["colourings"] == ["kraken2", "coverage"]
    assert "coverage" not in solve_benches(
        ["bubble_strain_2"], tmp_path / "default", kraken_output=bubble_kraken, taxdump=taxdump
    )["benches"][0]["colourings"]
    assert [entry["name"] for entry in row["colourings_used"]] == ["kraken2", "coverage"]
    assert "coverage" in row["namespaces"]
    assert "colourings_skipped" not in row
    assert [entry["name"] for entry in summary["colourings_used"]] == ["kraken2", "coverage"]
    solved = work / "solve" / "bubble_strain_2"
    assert [
        entry["name"]
        for entry in json.loads((solved / "metrics.json").read_text(encoding="utf-8"))["colourings_used"]
    ] == ["kraken2", "coverage"]
    manifest = json.loads((solved / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["colourings_requested"] == ["kraken2", "coverage"]
    assert [entry["name"] for entry in manifest["colourings_used"]] == ["kraken2", "coverage"]
    for entry in manifest["colourings_used"]:
        assert set(entry) == {
            "name",
            "namespace",
            "variant",
            "method",
            "parameters",
            "source",
            "status",
            "n_colour_ids",
        }
        assert entry["status"] == "applied"
        assert entry["source"]["tool"] == "metametro"
        assert entry["n_colour_ids"] > 0


def test_default_solve_records_the_default_colourings_used(
    tmp_path: Path,
    taxdump: Path,
    bubble_kraken: Path,
) -> None:
    """Without --colouring the build stays MetaMetro's default set and records it as colourings_used."""
    summary = solve_benches(["bubble_strain_2"], tmp_path / "work", kraken_output=bubble_kraken, taxdump=taxdump)
    row = summary["benches"][0]
    assert row["build_options"]["colourings"] is None
    assert [entry["name"] for entry in row["colourings_used"]] == row["colourings"]
    assert "kraken2" in [entry["name"] for entry in row["colourings_used"]]


def test_identity_match_is_null_without_a_canonical_identity(
    tmp_path: Path, taxdump: Path, bubble_kraken: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A built bench for which MetaMetro pins no canonical identity gets identity_match null, not false.

    Every in-process bench has a canonical identity in MetaMetro 0.35.0 and the
    benches without one are external (no pin), so the lookup is stubbed here.
    """
    monkeypatch.setattr("metamalevich.solve._canonical_identity", lambda _bench: None)
    row = solve_benches(["bubble_strain_2"], tmp_path / "work", kraken_output=bubble_kraken, taxdump=taxdump)[
        "benches"
    ][0]
    assert row["build_status"] == "built"
    assert row["identity_canonical"] is None
    assert row["identity_as_built"]
    assert row["identity_match"] is None


def test_metametro_version_and_commit_come_from_the_installed_package(
    tmp_path: Path, taxdump: Path, bubble_kraken: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The row reports what the installed-package lookups return, not a constant."""
    monkeypatch.setattr("metamalevich.solve._metametro_version", lambda: "9.9.9-test")
    monkeypatch.setattr("metamalevich.solve._metametro_commit", lambda: "c0ffee")
    row = solve_benches(["bubble_strain_2"], tmp_path / "work", kraken_output=bubble_kraken, taxdump=taxdump)[
        "benches"
    ][0]
    assert row["metametro_version"] == "9.9.9-test"
    assert row["metametro_commit"] == "c0ffee"


def test_metametro_commit_reads_the_installed_checkout() -> None:
    """The editable install points at external/MetaMetro, so its HEAD is the commit."""
    import subprocess

    from metamalevich.solve import _metametro_commit

    submodule = Path(__file__).resolve().parents[1] / "external" / "MetaMetro"
    head = subprocess.run(
        ["git", "-C", str(submodule), "rev-parse", "HEAD"], capture_output=True, text=True, check=True
    ).stdout.strip()
    assert _metametro_commit() == head


def test_metametro_version_reads_package_metadata(monkeypatch: pytest.MonkeyPatch) -> None:
    import importlib.metadata

    from metamalevich.solve import _metametro_version

    monkeypatch.setattr(importlib.metadata, "version", lambda name: f"{name}-from-metadata")
    assert _metametro_version() == "metametro-from-metadata"


def test_rank_f1_is_zero_when_resolved_calls_have_no_hit() -> None:
    """A Shigella call on E. coli gold is resolved at genus and species but wrong: P = R = F1 = 0."""
    from metamalevich.evaluate import rank_metrics

    metrics = rank_metrics({"u": 622}, {"u": {562}}, _rank_taxonomy())
    for rank in ("genus", "species"):
        assert metrics[rank]["resolved"] == 1
        assert metrics[rank]["hits"] == 0
        assert metrics[rank]["precision"] == 0.0
        assert metrics[rank]["recall"] == 0.0
        assert metrics[rank]["f1"] == 0.0



def test_rank_f1_is_null_without_labelled_unitigs() -> None:
    """With n == 0 recall is undefined, so precision, recall and F1 are all null."""
    from metamalevich.evaluate import rank_metrics

    metrics = rank_metrics({}, {}, _rank_taxonomy())
    for rank in ("genus", "species"):
        assert metrics[rank]["n"] == 0
        assert metrics[rank]["recall"] is None
        assert metrics[rank]["f1"] is None


def test_build_failure_fails_only_its_bench(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """An exception inside MetaMetro build() becomes a row error; other benches still run."""
    import importlib

    from metametro.errors import ContractError

    _phage_not_ready(monkeypatch, [], [])
    monkeypatch.delenv("TAXDUMP", raising=False)
    module = importlib.import_module("metametro.bench.build")

    def boom(name, **_kw):
        raise ContractError(["megahit exited with code 1"])

    monkeypatch.setattr(module, "build", boom)
    summary = solve_benches(["phage_10", "bubble_strain_2"], tmp_path / "work")
    phage, bubble = summary["benches"]
    assert phage["build_status"] == "error"
    assert phage["solved"] is False
    assert "megahit exited with code 1" in phage["error"]
    assert bubble["build_status"] == "skipped"
    assert summary["ok"] is False
    assert summary["status"] == "incomplete"


def test_unknown_build_status_becomes_a_row_error(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """An unexpected MetaMetro build status becomes a row error instead of aborting the call."""
    import importlib
    from types import SimpleNamespace

    from metametro.bench.registry import resolve

    _phage_not_ready(monkeypatch, [], [])
    monkeypatch.delenv("TAXDUMP", raising=False)
    module = importlib.import_module("metametro.bench.build")

    def weird(name, *, outdir, **_kw):
        return SimpleNamespace(
            spec=resolve(name),
            outdir=Path(outdir),
            status="mystery",
            colourings=(),
            identity=None,
        )

    monkeypatch.setattr(module, "build", weird)
    summary = solve_benches(["phage_10", "bubble_strain_2"], tmp_path / "work")
    phage, bubble = summary["benches"]
    assert phage["build_status"] == "error"
    assert phage["solved"] is False
    assert "unexpected build status: mystery" in phage["error"]
    assert bubble["build_status"] == "skipped"
    assert summary["ok"] is False
    assert summary["status"] == "incomplete"


def test_pin_programming_error_is_not_swallowed(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """KeyError or TypeError inside pin lookup propagates instead of turning into a row error."""
    monkeypatch.setattr(
        "metamalevich.solve._kraken_pin_index",
        lambda _bench: (_ for _ in ()).throw(KeyError("bug")),
    )
    with pytest.raises(KeyError, match="bug"):
        solve_benches(["phage_10"], tmp_path / "work")


def test_explicit_kraken_with_broken_pin_names_the_pin_error(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, bubble_kraken: Path
) -> None:
    """When a pin is broken and explicit kraken is passed without taxdump, report the pin error."""
    import importlib

    from metametro.errors import ContractError

    monkeypatch.delenv("TAXDUMP", raising=False)
    module = importlib.import_module("metametro.bench.kraken_pin")

    def broken(bench, **_kw):
        raise ContractError(["SHA-256 mismatch on nodes.kraken"])

    monkeypatch.setattr(module, "kraken_pin", broken)
    with pytest.raises(ValueError, match=r"is invalid .*SHA-256 mismatch.*pass --taxdump"):
        solve_benches(["phage_10"], tmp_path / "work", kraken_output=bubble_kraken)


def test_taxdump_path_and_sha256_are_recorded_for_cli_env_and_pin(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, taxdump: Path
) -> None:
    """cli, env, and pin TAXDUMP sources record their resolved path and content SHA-256."""
    _phage_not_ready(monkeypatch, [], [])
    _contract_build(monkeypatch)

    cli_summary = solve_benches(["phage_10"], tmp_path / "cli", taxdump=taxdump)
    cli_row = cli_summary["benches"][0]
    assert cli_summary["taxdump_path"] == str(taxdump.resolve())
    assert cli_row["taxdump_path"] == str(taxdump.resolve())
    assert len(cli_summary["taxdump_sha256"]) == 64
    assert cli_row["taxdump_sha256"] == cli_summary["taxdump_sha256"]

    monkeypatch.setenv("TAXDUMP", str(taxdump))
    env_summary = solve_benches(["phage_10"], tmp_path / "env")
    assert env_summary["taxdump_source"] == "env"
    assert env_summary["taxdump_path"] == str(taxdump.resolve())
    assert env_summary["taxdump_sha256"] == cli_summary["taxdump_sha256"]

    # Modifying names.dmp changes taxdump_sha256 even when the directory basename is unchanged.
    names_file = taxdump / "names.dmp"
    names_file.write_text(names_file.read_text(encoding="utf-8") + "999\t|\tExtra\t|\t\t|\tscientific name\t|\n", encoding="utf-8")
    changed_summary = solve_benches(["phage_10"], tmp_path / "changed", taxdump=taxdump)
    assert changed_summary["taxdump_sha256"] != cli_summary["taxdump_sha256"]

    monkeypatch.delenv("TAXDUMP", raising=False)
    pin_summary = solve_benches(["phage_10"], tmp_path / "pin")
    pin_row = pin_summary["benches"][0]
    assert pin_row["taxdump_source"] == "pin"
    assert Path(pin_row["taxdump_path"]).is_dir()
    assert len(pin_row["taxdump_sha256"]) == 64


def test_ci_tool_environments_are_pinned_without_defaults() -> None:
    """MEGAHIT and SAMOVAR CI env files pin exact versions and use nodefaults."""
    import yaml

    repo = Path(__file__).resolve().parents[1]
    tools_env = yaml.safe_load((repo / "environment-ci-tools.yml").read_text(encoding="utf-8"))
    assert "nodefaults" not in tools_env["channels"]
    assert "defaults" not in tools_env["channels"]
    assert "megahit=1.2.9=haf24da9_8" in tools_env["dependencies"]

    samovar_env = yaml.safe_load((repo / "environment-samovar-ci.yml").read_text(encoding="utf-8"))
    assert "nodefaults" not in samovar_env["channels"]
    assert "defaults" not in samovar_env["channels"]
    for dep in samovar_env["dependencies"]:
        if isinstance(dep, str):
            assert ">=" not in dep and "<" not in dep, dep
            assert "=" in dep, dep
        elif isinstance(dep, dict) and "pip" in dep:
            for pip_dep in dep["pip"]:
                assert "==" in pip_dep and ">=" not in pip_dep, pip_dep

    workflow = (repo / ".github/workflows/full-tests.yml").read_text(encoding="utf-8")
    assert "environment-ci-tools.yml" in workflow
    assert "environment-samovar-ci.yml" in workflow
    yaml.safe_load(workflow)


def test_solve_writes_metrics_json_and_profile_l1_against_gold(
    tmp_path: Path, taxdump: Path, bubble_kraken: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """#1194: solve writes metrics.json in workdir and scores length-weighted profile L1 against gold."""
    _patch_gold(monkeypatch, {"S": "562", "A": "562", "B": "561", "T": "561,562"})
    summary = solve_benches(
        ["bubble_strain_2"], tmp_path / "work", kraken_output=bubble_kraken, taxdump=taxdump
    )
    row = summary["benches"][0]
    assert row["solved"] is True
    assert summary["ok"] is True
    metrics_file = Path(row["metrics_path"])
    assert metrics_file == tmp_path / "work" / "solve" / "bubble_strain_2" / "metrics.json"
    saved = json.loads(metrics_file.read_text(encoding="utf-8"))
    assert saved["metrics"] == row["metrics"]
    assert saved["metrics_reason"] is None
    # S (8 bp) + A (6 bp) + B (6 bp) = 20/28 resolved to genus 561; T (8 bp) unclassified (0).
    # Gold genus is 100% 561, so genus L1 = |20/28 - 1| + |8/28 - 0| = 16/28.
    assert row["metrics"]["profile_genus"]["l1"] == pytest.approx(16 / 28)
    assert row["metrics"]["exact"]["l1"] == pytest.approx(16 / 28)


def _gold_solve(
    tmp_path: Path, taxdump: Path, kraken: Path, monkeypatch: pytest.MonkeyPatch, gold: dict[str, str]
) -> dict:
    _patch_gold(monkeypatch, gold)
    summary = solve_benches(["bubble_strain_2"], tmp_path / "work", kraken_output=kraken, taxdump=taxdump)
    return summary["benches"][0]


def test_gold_above_genus_gives_a_null_genus_profile_with_a_reason(
    tmp_path: Path, taxdump: Path, bubble_kraken: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """M1a: every gold label is a family, so there is no gold genus profile to score against."""
    row = _gold_solve(tmp_path, taxdump, bubble_kraken, monkeypatch, {"S": "543", "A": "543", "B": "543", "T": "543"})
    metrics = row["metrics"]
    assert metrics is not None
    assert metrics["profile_genus"] is None
    assert metrics["profile_genus_reason"] == "no gold taxon labels have a genus ancestor"
    assert "l1" in metrics["exact"]


def test_gold_taxids_outside_the_taxdump_null_the_metrics(
    tmp_path: Path, taxdump: Path, bubble_kraken: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """M1b: gold ids that the loaded TAXDUMP does not know give null metrics, not zero scores."""
    row = _gold_solve(
        tmp_path, taxdump, bubble_kraken, monkeypatch, {"S": "999991", "A": "999991", "B": "999992", "T": "999992"}
    )
    assert row["metrics"] is None
    assert row["solved"] is False
    assert "not in the loaded taxdump" in row["metrics_reason"]
    assert "999991" in row["metrics_reason"]
    saved = json.loads(Path(row["metrics_path"]).read_text(encoding="utf-8"))
    assert saved["metrics"] is None


def test_genus_profile_predictions_use_only_unitigs_with_a_gold_genus(
    tmp_path: Path, taxdump: Path, bubble_kraken: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """M2: B and T have gold above genus, so their length stays out of the predicted genus profile."""
    row = _gold_solve(tmp_path, taxdump, bubble_kraken, monkeypatch, {"S": "562", "A": "562", "B": "543", "T": "543"})
    genus = row["metrics"]["profile_genus"]
    # S + A (14 bp) are all genus 561 in gold and in the prediction. Counting B (561) and T (0)
    # in the prediction would give an L1 of 14/28.
    assert genus["l1"] == pytest.approx(0.0)
    assert genus["bray_curtis"] == pytest.approx(0.0)
    # N6: exact profile still uses all labelled unitigs (B and T carry gold 543, pred 561 and 0).
    assert row["metrics"]["exact"]["l1"] == pytest.approx(1.0)


def _two_genus_taxdump(tmp_path: Path, taxdump: Path) -> Path:
    """The test TAXDUMP plus Shigella (620), a second genus under the family 543."""
    with (taxdump / "nodes.dmp").open("a", encoding="utf-8") as handle:
        handle.write("620\t|\t543\t|\tgenus\t|\t\t|\n")
    with (taxdump / "names.dmp").open("a", encoding="utf-8") as handle:
        handle.write("620\t|\tShigella\t|\t\t|\tscientific name\t|\n")
    return taxdump


def test_profile_l1_counts_over_prediction_label_splits_and_calls_above_genus(
    tmp_path: Path, taxdump: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """M3: over-predicted taxon, an equal-split multi-label gold unitig, and a call above genus (taxon 0).

    Unitig lengths: S 8, A 6, B 6, T 8 (28 bp).
    Predicted: S 562 (species under 561), A 620, B 543 (family, above genus -> taxon 0), T 620.
    Gold: S 561, A 561, B 561+620 (3 bp each), T 620.
    Genus: pred 561 = 8, 620 = 14, 0 = 6; gold 561 = 17, 620 = 11, so L1 = (9 + 3 + 6) / 28 = 18 / 28.
    (Dropping B instead of counting it as taxon 0 would give L1 = |8/22 - 17/28| + |14/22 - 11/28| != 18/28.)
    Exact: pred 562 = 8, 620 = 14, 543 = 6; gold 561 = 17, 620 = 11, so L1 = (17 + 8 + 3 + 6) / 28 = 34 / 28.
    """
    directory = _two_genus_taxdump(tmp_path, taxdump)
    kraken = tmp_path / "kraken_over.tsv"
    kraken.write_text(
        "C\tS\t562\t100\t562:20\nC\tA\t620\t100\t620:20\nC\tB\t543\t100\t543:20\nC\tT\t620\t100\t620:20\n",
        encoding="utf-8",
    )
    row = _gold_solve(tmp_path, directory, kraken, monkeypatch, {"S": "561", "A": "561", "B": "561,620", "T": "620"})
    metrics = row["metrics"]
    genus = metrics["profile_genus"]
    assert genus["l1"] == pytest.approx(18 / 28)
    assert genus["bray_curtis"] == pytest.approx(genus["l1"] / 2)
    assert genus["jaccard"] == pytest.approx(1.0)
    assert metrics["exact"]["l1"] == pytest.approx(34 / 28)
    assert metrics["exact"]["bray_curtis"] == pytest.approx(metrics["exact"]["l1"] / 2)
    # Exact sets: pred {562, 620, 543}, gold {561, 620} -> Jaccard = 1/4 = 0.25 (presence_f1 = 0.4, M10).
    assert metrics["exact"]["jaccard"] == pytest.approx(0.25)


def test_gold_digest_refusal_has_its_own_metrics_reason(
    tmp_path: Path, taxdump: Path, bubble_kraken: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """M5: a gold.sha256 or canonical-gold refusal is not reported as missing gold labels."""
    import metametro.bench as bench
    from metametro.errors import ContractError

    def refuse(*_args, **_kwargs):
        raise ContractError(
            [
                "gold digest 46fc is not the canonical bubble_strain_2 gold dae6; "
                "the ground truth is from another MetaMetro version, rebuild the bench"
            ]
        )

    monkeypatch.setattr(bench, "load_bench_gold", refuse)
    summary = solve_benches(["bubble_strain_2"], tmp_path / "work", kraken_output=bubble_kraken, taxdump=taxdump)
    row = summary["benches"][0]
    assert row["metrics"] is None
    assert row["solved"] is False
    assert row["metrics_reason"].startswith("gold digest check failed: ")
    assert "no gold taxon labels on this bench" not in row["metrics_reason"]


def test_partially_unknown_gold_taxids_null_the_metrics(
    tmp_path: Path, taxdump: Path, bubble_kraken: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """F-E1: if any gold taxon id is missing from the TAXDUMP, metrics is null and solved is False."""
    row = _gold_solve(
        tmp_path, taxdump, bubble_kraken, monkeypatch, {"S": "562", "A": "562", "B": "999991", "T": "999991"}
    )
    assert row["metrics"] is None
    assert row["solved"] is False
    assert "not in the loaded taxdump" in row["metrics_reason"]
    assert "999991" in row["metrics_reason"]


def test_canonical_in_error_path_is_not_misclassified_as_gold_digest_failure(
    tmp_path: Path, taxdump: Path, bubble_kraken: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """F-M5: a missing-gold path containing 'canonical' keeps the missing-gold reason."""
    import metametro.bench as bench
    from metametro.errors import ContractError

    def missing(*_args, **_kwargs):
        raise ContractError(["no gold taxon labels under /data/canonical_runs/x/ground_truth"])

    monkeypatch.setattr(bench, "load_bench_gold", missing)
    summary = solve_benches(["bubble_strain_2"], tmp_path / "work", kraken_output=bubble_kraken, taxdump=taxdump)
    row = summary["benches"][0]
    assert row["metrics"] is None
    assert row["solved"] is False
    assert row["metrics_reason"].startswith("no gold taxon labels on this bench: ")


_USED_FIELDS = {"name", "namespace", "variant", "method", "parameters", "source", "status", "n_colour_ids"}


def test_colourings_used_records_every_field_in_each_output(
    tmp_path: Path,
    taxdump: Path,
    bubble_kraken: Path,
) -> None:
    """#199: the row, the summary, metrics.json and manifest.json carry the same structured block."""
    work = tmp_path / "work"
    summary = solve_benches(
        ["bubble_strain_2"], work, ("kraken2", "coverage"), kraken_output=bubble_kraken, taxdump=taxdump
    )
    row = summary["benches"][0]
    solved = work / "solve" / "bubble_strain_2"
    metrics = json.loads((solved / "metrics.json").read_text(encoding="utf-8"))["colourings_used"]
    manifest = json.loads((solved / "manifest.json").read_text(encoding="utf-8"))["colourings_used"]
    assert row["colourings_used"] == metrics == manifest == summary["colourings_used"]
    by_name = {entry["name"]: entry for entry in row["colourings_used"]}
    assert by_name["coverage"]["namespace"] == "coverage"
    assert by_name["coverage"]["variant"] == "coverage"
    assert by_name["kraken2"]["method"] == "Kraken2 classification"
    assert all(set(entry) == _USED_FIELDS for entry in row["colourings_used"])


def test_two_variants_of_one_colouring_differ_in_colourings_used(
    tmp_path: Path,
    taxdump: Path,
    bubble_kraken: Path,
     ) -> None:
    """#199: a variant is a separate registered name, so two variants give different colourings_used."""
    import importlib

    from metametro.bench.colourings import register, registered_names, unregister

    build_module = importlib.import_module("metametro.bench.build")

    def variant(clusters: int):
        def run(graph, ctx):
            ctx.composition_n_clusters = clusters
            from metametro.bench import colourings as registry

            return registry._composition(graph, ctx)

        return run

    for name, clusters in (("composition_kmeans_k4", 4), ("composition_kmeans_k8", 8)):
        if name not in registered_names():
            register(name, variant(clusters), namespace="composition", auto=False)
    used = {}
    for name in ("composition_kmeans_k4", "composition_kmeans_k8"):
        summary = solve_benches(
            ["bubble_strain_2"],
            tmp_path / name,
            ("kraken2", name),
            kraken_output=bubble_kraken,
            taxdump=taxdump,
        )
        used[name] = summary["benches"][0]["colourings_used"]
    assert used["composition_kmeans_k4"] != used["composition_kmeans_k8"]
    again = solve_benches(
        ["bubble_strain_2"],
        tmp_path / "again",
        ("kraken2", "composition_kmeans_k4"),
        kraken_output=bubble_kraken,
        taxdump=taxdump,
    )["benches"][0]["colourings_used"]
    assert again == used["composition_kmeans_k4"]


def test_a_selected_colouring_that_writes_no_colours_is_an_error_row(
    tmp_path: Path,
    taxdump: Path,
    bubble_kraken: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """#199: a selected colouring that builds but leaves its layer empty fails that bench with a JSON summary."""
    from metametro.bench.colourings import register, registered_names, unregister

    if "review_copy" not in registered_names():
        register("review_copy", lambda graph, ctx: graph, namespace="review_copy", auto=False)
    code = main(
        [
            "solve",
            "--bench",
            "bubble_strain_2",
            "--colouring",
            "kraken2",
            "--colouring",
            "review_copy",
            "--kraken-output",
            str(bubble_kraken),
            "--taxdump",
            str(taxdump),
            "--workdir",
            str(tmp_path / "work"),
        ]
    )
    captured = capsys.readouterr()
    summary = json.loads(captured.out)
    row = summary["benches"][0]
    assert code == 1
    assert summary["ok"] is False
    assert row["build_status"] == "error"
    assert "review_copy" in row["error"]
    assert "Traceback" not in captured.err
    by_name = {entry["name"]: entry for entry in row["colourings_used"]}
    assert by_name["review_copy"]["n_colour_ids"] == 0


def test_default_solve_records_colouring_parameters_and_skipped_status(
    tmp_path: Path,
    taxdump: Path,
    bubble_kraken: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """#199: default solve records parameters and marks a skipped default colouring status=skipped."""
    from metametro.bench import colourings as registry

    summary = solve_benches(
        ["bubble_strain_2"], tmp_path / "full", kraken_output=bubble_kraken, taxdump=taxdump
    )
    by_name = {entry["name"]: entry for entry in summary["benches"][0]["colourings_used"]}
    assert by_name["composition_kmeans"]["parameters"] == {
        "composition_k": 4,
        "composition_n_clusters": 8,
        "composition_seed": 0,
    }
    assert by_name["decaying"]["parameters"] == {
        "decay": 0.5,
        "decay_iterations": 4,
        "decay_threshold": 0.5,
    }

    import dataclasses

    monkeypatch.setitem(
        registry._REGISTRY,
        "decaying",
        dataclasses.replace(registry._REGISTRY["decaying"], available=lambda _g, _c: False),
    )
    skipped_summary = solve_benches(
        ["bubble_strain_2"], tmp_path / "skipped", kraken_output=bubble_kraken, taxdump=taxdump
    )
    row = skipped_summary["benches"][0]
    assert row["colourings_skipped"] == ["decaying"]
    skipped_by_name = {entry["name"]: entry for entry in row["colourings_used"]}
    assert skipped_by_name["decaying"]["status"] == "skipped"
    assert skipped_by_name["decaying"]["n_colour_ids"] == 0


def test_metametro_bench_reads_manifest_parameters_source_and_rejects_unknown(
    tmp_path: Path,
    bubble_kraken: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """#199: --metametro-bench reads parameters and source from manifest.yaml and validates --colouring."""
    from metametro.bench.build import build

    custom_dir = tmp_path / "custom"
    default_dir = tmp_path / "default"
    custom_bench = build(
        "bubble_strain_2",
        root=custom_dir,
        kraken_output=bubble_kraken,
        composition_k=3,
        composition_n_clusters=3,
    ).outdir
    default_bench = build(
        "bubble_strain_2",
        root=default_dir,
        kraken_output=bubble_kraken,
        composition_k=4,
        composition_n_clusters=8,
    ).outdir

    assert main(["--metametro-bench", str(custom_bench)]) == 0
    custom_json = json.loads(capsys.readouterr().out)
    custom_used = {entry["name"]: entry for entry in custom_json["colourings_used"]}
    assert custom_used["composition_kmeans"]["parameters"] == {
        "composition_k": 3,
        "composition_n_clusters": 3,
    }
    assert custom_used["decaying"]["parameters"] is None
    assert custom_used["composition_kmeans"]["source"]["tool"] == "metametro"
    assert custom_used["composition_kmeans"]["source"]["version"] is not None

    assert main(["--metametro-bench", str(default_bench)]) == 0
    default_json = json.loads(capsys.readouterr().out)
    assert custom_json["colourings_used"] != default_json["colourings_used"]

    # Namespace token resolves to the colouring recorded in manifest.yaml.
    assert main(["--metametro-bench", str(custom_bench), "--colouring", "composition"]) == 0
    ns_json = json.loads(capsys.readouterr().out)
    (comp_entry,) = ns_json["colourings_used"]
    assert comp_entry["name"] == "composition_kmeans"
    assert comp_entry["parameters"] == {"composition_k": 3, "composition_n_clusters": 3}

    # Unknown name fails with exit 1 and a clear message, no traceback.
    assert main(["--metametro-bench", str(custom_bench), "--colouring", "no_such_layer"]) == 1
    captured = capsys.readouterr()
    assert "unknown colouring or namespace" in captured.err
    assert "Traceback" not in captured.err


@pytest.mark.mandatory
def test_solve_with_metax_weighted_classify_gz_uses_color_weights(
    tmp_path: Path, taxdump: Path
) -> None:
    """solve_benches supports MetaMetro 0.41.0 metax weighted classify.txt.gz (#1382)."""
    import gzip

    # bubble_strain_2 CFA node ids are S, A, B, T.
    metax_gz = tmp_path / "sample.classify.txt.gz"
    lines = [
        "read_id	taxid	rank	taxids	shares",
        "S	562	species	562;561	0.80;0.20",
        "A	562	species	562	1.0",
        "B	561	genus	561	1.0",
        "T	0	no rank	0	1.0",
    ]
    with gzip.open(metax_gz, "wt", encoding="utf-8") as handle:
        handle.write("\n".join(lines) + "\n")

    summary = solve_benches(
        ["bubble_strain_2"],
        tmp_path / "work",
        colourings=["metax"],
        metax_output=metax_gz,
        taxdump=taxdump,
        resolver="probability_sum",
    )
    assert summary["taxonomic_layer"] == "metax"
    row = summary["benches"][0]
    assert row["build_status"] == "built", row
    assert row["metax_input"] == "given"
    assert row["n_coloured_unitigs"] == 3

    # Unweighted bench build carries both taxa on S; weighted CFA->CDBG preserves 0.8 / 0.2 shares
    from metametro.contracts.classifiers import colour_from_metax_file_weighted
    from metametro.converters.cfa_to_cdbg import cfa_to_cdbg
    from metametro.formats.cfa import load_cfa

    from metamalevich.solve import _colour_distributions
    from metamalevich.tocumg import load_selected

    bench_dir = tmp_path / "work" / "bubble_strain_2"
    graph = load_selected(bench_dir, ["metax"])
    dists = _colour_distributions(graph, namespace="metax")
    s_uid = next(m.unitig_id for m in graph.mapping if m.cfa_node_id == "S")
    assert set(dists[s_uid]) == {562, 561}

    weighted_cfa = colour_from_metax_file_weighted(load_cfa(bench_dir / "cfa"), metax_gz)
    weighted_cdbg = cfa_to_cdbg(weighted_cfa)
    w_dists = _colour_distributions(weighted_cdbg, namespace="metax")
    ws_uid = next(m.unitig_id for m in weighted_cdbg.mapping if m.cfa_node_id == "S")
    assert w_dists[ws_uid][562] == pytest.approx(0.8)
    assert w_dists[ws_uid][561] == pytest.approx(0.2)

    metrics_payload = json.loads(Path(row["metrics_path"]).read_text(encoding="utf-8"))
    by_name = {item["name"]: item for item in metrics_payload["colourings_used"]}
    assert "metax" in by_name
    assert by_name["metax"]["method"] == "Metax classification"


@pytest.mark.mandatory
def test_solve_with_metax_two_column_tsv_skips_unclassified_zero(
    tmp_path: Path, taxdump: Path
) -> None:
    """solve_benches supports 2-column seq_id\ttaxid Metax 0.9.x TSV (#1382)."""
    metax_tsv = tmp_path / "classify.txt"
    metax_tsv.write_text("S	562\nA	562\nB	561\nT	0\n", encoding="utf-8")

    summary = solve_benches(
        ["bubble_strain_2"],
        tmp_path / "work",
        colourings=["metax"],
        metax_output=metax_tsv,
        taxdump=taxdump,
    )
    assert summary["taxonomic_layer"] == "metax"
    row = summary["benches"][0]
    assert row["build_status"] == "built", row
    assert row["metax_input"] == "given"
    assert row["n_coloured_unitigs"] == 3


@pytest.mark.mandatory
def test_solve_with_metax_skips_without_input_and_rejects_no_taxonomic_layer(
    tmp_path: Path, taxdump: Path
) -> None:
    """metax without metax_output/metax_db skips cleanly; no taxonomic layer raises."""
    summary = solve_benches(
        ["bubble_strain_2"],
        tmp_path / "work",
        colourings=["metax"],
        taxdump=taxdump,
    )
    assert summary["taxonomic_layer"] == "metax"
    row = summary["benches"][0]
    assert row["build_status"] == "skipped"
    assert "no metax input" in row["skipped"]

    with pytest.raises(ValueError, match="taxonomic colouring"):
        solve_benches(
            ["bubble_strain_2"],
            tmp_path / "work2",
            colourings=["decaying"],
            taxdump=taxdump,
        )


@pytest.mark.mandatory
def test_cli_solve_forwards_metax_flags(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """CLI --metax-output, --metax-db, and --metax-dmp-dir forward to solve_benches (#1382)."""
    from metamalevich.cli import main

    captured: dict = {}

    def _fake_solve(names, workdir, colourings, **kwargs):
        captured["names"] = list(names)
        captured["colourings"] = colourings
        captured.update(kwargs)
        return {"ok": True, "benches": []}

    monkeypatch.setattr("metamalevich.solve.solve_benches", _fake_solve)
    rc = main([
        "solve",
        "--bench", "bubble_strain_2",
        "--colouring", "metax",
        "--metax-output", str(tmp_path / "c.txt"),
        "--metax-db", str(tmp_path / "db.mxi"),
        "--metax-dmp-dir", str(tmp_path / "dmp"),
        "--workdir", str(tmp_path / "w"),
    ])
    assert rc == 0
    assert captured["colourings"] == ["metax"]
    assert captured["metax_output"] == tmp_path / "c.txt"
    assert captured["metax_db"] == tmp_path / "db.mxi"
    assert captured["metax_dmp_dir"] == tmp_path / "dmp"
