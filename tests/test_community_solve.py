"""Mandatory: community solve paints MetaMetro colourings and scores origin genomes."""

from __future__ import annotations

from pathlib import Path

import pytest

from metamalevich.community_solve import remap_kraken_ids, solve_community_work

pytestmark = pytest.mark.mandatory

_FASTG = """\
>NODE_1_length_12_cov_2.0000_ID_1;
ACGTACGTACGT
>NODE_1_length_12_cov_2.0000_ID_1';
ACGTACGTACGT
>NODE_2_length_12_cov_1.0000_ID_3;
TGCATGCATGCA
>NODE_2_length_12_cov_1.0000_ID_3';
TGCATGCATGCA
"""

_KRAKEN = """\
C\tNODE_1_length_12_cov_2.0000_ID_1\t10\t12\t10:12
C\tNODE_2_length_12_cov_1.0000_ID_3\t20\t12\t20:12
"""


_ENGINE = '''\
class NCBITaxonomyParser:
    """Test double for Samovar rank walks on a tiny nodes.dmp."""

    def __init__(self, nodes_dmp_path):
        self.tree = {}
        with open(nodes_dmp_path, encoding="utf-8") as handle:
            for line in handle:
                parts = line.split("\\t|\\t")
                if len(parts) < 3:
                    continue
                self.tree[int(parts[0])] = (int(parts[1]), parts[2].strip().rstrip("|").strip())

    def get_ancestor_by_rank(self, tax_id, target_rank):
        current = int(tax_id)
        seen = set()
        while current in self.tree and current not in seen:
            seen.add(current)
            parent, rank = self.tree[current]
            if rank == target_rank:
                return current
            if parent == current:
                return None
            current = parent
        return None
'''


def _taxdump(directory: Path) -> Path:
    directory.mkdir()
    nodes = (
        (1, 1, "no rank"),
        (10, 1, "species"),
        (20, 1, "species"),
    )
    names = ((1, "root"), (10, "Alpha"), (20, "Beta"))
    (directory / "nodes.dmp").write_text(
        "".join(f"{taxon}\t|\t{parent}\t|\t{rank}\t|\t\t|\n" for taxon, parent, rank in nodes),
        encoding="utf-8",
    )
    (directory / "names.dmp").write_text(
        "".join(f"{taxon}\t|\t{name}\t|\t\t|\tscientific name\t|\n" for taxon, name in names),
        encoding="utf-8",
    )
    return directory


def _work(tmp_path: Path) -> tuple[Path, Path]:
    work = tmp_path / "work"
    (work / "megahit" / "intermediate_contigs").mkdir(parents=True)
    (work / "megahit" / "assembly.fastg").write_text(_FASTG, encoding="utf-8")
    (work / "megahit" / "intermediate_contigs" / "k3.contigs.fa").write_text(">c\nACGT\n", encoding="utf-8")
    (work / "reprofile").mkdir()
    (work / "reprofile" / "contigs.kraken").write_text(_KRAKEN, encoding="utf-8")
    sim = work / "sim"
    sim.mkdir()
    (sim / "GCF_1.fna").write_text(">GCF_1\nACGTACGTACGTACGTACGT\n", encoding="utf-8")
    (sim / "GCF_2.fna").write_text(">GCF_2\nTGCATGCATGCATGCATGCA\n", encoding="utf-8")
    accessions = tmp_path / "accessions.tsv"
    accessions.write_text(
        "pair_id\trole\tgenus\taccession\torganism_name\ttax_id\n"
        "a\tsim\tA\tGCF_1.1\tAlpha\t10\n"
        "b\tsim\tB\tGCF_2.1\tBeta\t20\n",
        encoding="utf-8",
    )
    return work, accessions


def _example_env(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    taxdump = _taxdump(tmp_path / "taxdump")
    engine_dir = tmp_path / "samovar_src"
    engine_dir.mkdir()
    (engine_dir / "taxonomy_engine.py").write_text(_ENGINE, encoding="utf-8")
    monkeypatch.setenv("TAXDUMP", str(taxdump))
    monkeypatch.setenv("SAMOVAR_SRC", str(engine_dir))


def test_community_solve_uses_metametro_colourings_and_origin_gold(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A community work directory is painted by MetaMetro and scored on origin genomes."""
    work, accessions = _work(tmp_path)
    _example_env(tmp_path, monkeypatch)
    summary = solve_community_work(
        work,
        tmp_path / "bench",
        accessions=accessions,
        colourings=("kraken2", "composition_kmeans", "coverage", "entropy"),
        resolver="hard",
        rank="species",
    )
    row = summary["benches"][0]
    assert summary["ok"] is True
    assert "kraken2" in row["namespaces"]
    assert "coverage" in row["namespaces"]
    assert "entropy" in row["namespaces"]
    assert summary["colourings_used"] == row["colourings_used"]
    assert [entry["name"] for entry in summary["colourings_used"]] == row["colourings"]
    assert all(entry["status"] == "applied" for entry in summary["colourings_used"])
    assert "composition" in row["namespaces"]
    assert "taxon" not in row["namespaces"]
    assert row["gold_source"] == "simulated_genome_kmers"
    assert row["n_origin_labelled"] == 2
    assert row["metrics"]["species"]["hits"] == 2
    gold = (tmp_path / "bench" / "ground_truth" / "taxon_nodes.tsv").read_text(encoding="utf-8")
    assert "n000001\t10" in gold
    assert "n000003\t20" in gold


def test_community_solve_stops_when_the_fastg_is_missing(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A community solve without the assembler FASTG stops before colouring."""
    work, accessions = _work(tmp_path)
    _example_env(tmp_path, monkeypatch)
    (work / "megahit" / "assembly.fastg").unlink()
    with pytest.raises(FileNotFoundError, match="MEGAHIT FASTG"):
        solve_community_work(work, tmp_path / "bench", accessions=accessions)


def test_community_solve_stops_when_taxonomy_env_is_unset(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Example community scores stop when TAXDUMP or SAMOVAR_SRC is unset."""
    work, accessions = _work(tmp_path)
    monkeypatch.delenv("TAXDUMP", raising=False)
    monkeypatch.delenv("SAMOVAR_SRC", raising=False)
    with pytest.raises(ValueError, match="TAXDUMP is unset"):
        solve_community_work(work, tmp_path / "bench", accessions=accessions)
    monkeypatch.setenv("TAXDUMP", str(_taxdump(tmp_path / "taxdump")))
    with pytest.raises(ValueError, match="SAMOVAR_SRC is unset"):
        solve_community_work(work, tmp_path / "bench2", accessions=accessions)


def test_remap_kraken_ids_rewrites_megahit_names(tmp_path: Path) -> None:
    """Example Kraken ids become MetaMetro CFA ids."""
    source = tmp_path / "contigs.kraken"
    source.write_text(_KRAKEN, encoding="utf-8")
    destination = tmp_path / "cfa.kraken"
    remap_kraken_ids(source, destination, {"n000001", "n000003"})
    text = destination.read_text(encoding="utf-8")
    assert "n000001" in text and "n000003" in text
    assert "NODE_1" not in text
