"""Mandatory cache signatures for rebuilt intermediates."""

from __future__ import annotations

from pathlib import Path

import pytest

import os

from metamalevich.bench import (
    cache_is_fresh,
    cache_signature,
    graph_cache_signature,
    kraken_cache_signature,
    write_cache_signature,
)

pytestmark = pytest.mark.mandatory


def test_cache_misses_when_parameters_change(tmp_path: Path) -> None:
    """A new top-k must not reuse edges built for a different top-k."""
    edges = tmp_path / "knn_edges.tsv"
    edges.write_text("edge_id\tsource\ttarget\n", encoding="utf-8")
    first = cache_signature({"top_k": 8, "min_sim": 0.15})
    write_cache_signature(edges, first)
    assert cache_is_fresh(edges, first) is True
    assert cache_is_fresh(edges, cache_signature({"top_k": 4, "min_sim": 0.15})) is False


def test_cache_misses_without_a_sidecar(tmp_path: Path) -> None:
    """An edge list left by an older run is rebuilt until it has a signature."""
    edges = tmp_path / "knn_edges.tsv"
    edges.write_text("edge_id\tsource\ttarget\n", encoding="utf-8")
    assert cache_is_fresh(edges, cache_signature({"top_k": 8})) is False


def test_kraken_and_graph_cache_invalidate_when_fasta_content_changes(tmp_path: Path) -> None:
    """Changing the FASTA content invalidates both Kraken and graph caches even with equal size and mtime."""
    kraken = tmp_path / "contigs.kraken"
    fasta = tmp_path / "contigs.fa"
    kraken.write_text("C\tn1\t10\t12\t10:4\n", encoding="utf-8")
    fasta.write_text(">n1\nACGTACGTACGT\n", encoding="utf-8")
    original_stat = fasta.stat()

    counts = tmp_path / "kraken_counts.tsv"
    edges = tmp_path / "knn_edges.tsv"
    counts.write_text("seq_id\ttaxon_id\tcount\n", encoding="utf-8")
    edges.write_text("source\ttarget\tweight\n", encoding="utf-8")

    k_sig1 = kraken_cache_signature(kraken, fasta)
    g_sig1 = graph_cache_signature(fasta, top_k=8, min_sim=0.15, max_nodes=2000)
    write_cache_signature(counts, k_sig1)
    write_cache_signature(edges, g_sig1)

    assert cache_is_fresh(counts, kraken_cache_signature(kraken, fasta)) is True
    assert cache_is_fresh(edges, graph_cache_signature(fasta, top_k=8, min_sim=0.15, max_nodes=2000)) is True

    # Overwrite FASTA with same byte length and restore mtime
    fasta.write_text(">n1\nTGCATGCATGCA\n", encoding="utf-8")
    os.utime(fasta, ns=(original_stat.st_atime_ns, original_stat.st_mtime_ns))
    assert fasta.stat().st_size == original_stat.st_size

    assert cache_is_fresh(counts, kraken_cache_signature(kraken, fasta)) is False
    assert cache_is_fresh(edges, graph_cache_signature(fasta, top_k=8, min_sim=0.15, max_nodes=2000)) is False

    # Refresh Kraken signature, then overwrite Kraken input with same size and mtime
    k_sig2 = kraken_cache_signature(kraken, fasta)
    write_cache_signature(counts, k_sig2)
    assert cache_is_fresh(counts, kraken_cache_signature(kraken, fasta)) is True
    kraken_stat = kraken.stat()
    kraken.write_text("C\tn1\t20\t12\t20:4\n", encoding="utf-8")
    os.utime(kraken, ns=(kraken_stat.st_atime_ns, kraken_stat.st_mtime_ns))
    assert kraken.stat().st_size == kraken_stat.st_size
    assert cache_is_fresh(counts, kraken_cache_signature(kraken, fasta)) is False
