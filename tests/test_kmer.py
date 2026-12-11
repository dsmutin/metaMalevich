"""Mandatory checks for the C++ composition graph."""

from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

from metamalevich.native import compile_tool, kmer_graph
from metamalevich.tables import read_tsv

pytestmark = pytest.mark.mandatory


def test_kmer_graph_writes_both_directions(tmp_path: Path) -> None:
    """Identical compositions become a pair of directed edges."""
    fasta = tmp_path / "contigs.fasta"
    fasta.write_text(
        ">a\n" + ("ACGT" * 20) + "\n>b\n" + ("ACGT" * 20) + "\n>c\n" + ("TTTT" * 20) + "\n",
        encoding="utf-8",
    )
    edges_path = tmp_path / "edges.tsv"
    kmer_graph(fasta, edges_path, top_k=2, min_sim=0.15)
    pairs = {(row["source"], row["target"]) for row in read_tsv(edges_path)}
    assert ("a", "b") in pairs
    assert ("b", "a") in pairs
    lengths = {row["node_id"] for row in read_tsv(Path(str(edges_path) + ".lengths.tsv"))}
    assert lengths == {"a", "b", "c"}


def test_kmer_graph_refuses_an_all_pairs_scan_past_the_limit(tmp_path: Path) -> None:
    """More sequences than --max-nodes stops before the quadratic comparison."""
    fasta = tmp_path / "contigs.fasta"
    fasta.write_text(">a\nACGT\n>b\nACGT\n>c\nTTTT\n", encoding="utf-8")
    binary = compile_tool("kmer_knn")
    result = subprocess.run(
        [str(binary), str(fasta), str(tmp_path / "edges.tsv"), "--max-nodes", "2"],
        check=False,
        capture_output=True,
        text=True,
    )
    assert result.returncode != 0
    assert "all-pairs" in result.stderr


def test_kmer_graph_rejects_above_max_nodes_with_actionable_error(tmp_path: Path) -> None:
    """#556: exceeding max_nodes raises ValueError mentioning --max-nodes and the workaround."""
    fasta = tmp_path / "three.fasta"
    fasta.write_text(">c1\nACGTACGTACGT\n>c2\nACGTACGTACGT\n>c3\nACGTACGTACGT\n", encoding="utf-8")
    with pytest.raises(ValueError, match=r"--max-nodes"):
        kmer_graph(fasta, tmp_path / "edges.tsv", top_k=2, min_sim=0.1, max_nodes=2)


def test_kmer_graph_rejects_invalid_max_nodes(tmp_path: Path) -> None:
    fasta = tmp_path / "one.fasta"
    fasta.write_text(">c1\nACGTACGTACGT\n", encoding="utf-8")
    with pytest.raises(ValueError, match="max_nodes must be an integer >= 1"):
        kmer_graph(fasta, tmp_path / "edges.tsv", top_k=1, min_sim=0.1, max_nodes=0)
    with pytest.raises(ValueError, match="max_nodes must be an integer >= 1"):
        kmer_graph(fasta, tmp_path / "edges.tsv", top_k=1, min_sim=0.1, max_nodes=True)


def test_kmer_graph_accepts_more_than_2000_contigs_when_max_nodes_is_raised(tmp_path: Path) -> None:
    """#556: raising max_nodes above 2000 lets kmer_knn process >2000 contigs."""
    fasta = tmp_path / "many.fasta"
    fasta.write_text(
        "".join(f">c{i}\nACGTACGTACGT\n" for i in range(2005)),
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match=r"2005 sequences exceeds --max-nodes 2000"):
        kmer_graph(fasta, tmp_path / "edges_fail.tsv", top_k=1, min_sim=0.99)
    out = kmer_graph(fasta, tmp_path / "edges_ok.tsv", top_k=1, min_sim=0.99, max_nodes=2010)
    assert out.is_file()
    lengths_lines = Path(str(out) + ".lengths.tsv").read_text(encoding="utf-8").splitlines()
    assert len(lengths_lines) == 2006  # header + 2005 contigs
