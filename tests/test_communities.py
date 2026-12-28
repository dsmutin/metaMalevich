"""Check the upstream community contracts used by historical comparisons."""

from pathlib import Path

import pytest
from metametro.bench.data.universal.catalog import pin_dir
from metametro.bench.data.universal.community import load_pairs
from metametro.bench.registry import resolve

pytestmark = pytest.mark.mandatory


@pytest.mark.parametrize("alias,rank,pairs", [
    ("heldout_genera", "species", 20), ("half_strains", "species", 10),
    ("low75", "genus", 75), ("low75half", "genus", 38),
    ("low75_enriched", "genus", 75), ("low75half_enriched", "genus", 38),
    ("high100", "family", 100), ("half100half", "family", 50),
    ("high100_enriched", "family", 100), ("half100half_enriched", "family", 50),
])
def test_upstream_community(alias, rank, pairs):
    """Aliases, ranks, complete pairs and read budgets come from MetaMetro."""
    spec = resolve(alias)
    assert spec.score_rank == rank and spec.pair_count == pairs
    assert spec.total_reads == (1_000_000 if alias.endswith("_enriched") else 100_000)
    rows = load_pairs(pin_dir(spec.name) / "accessions.tsv")
    assert len(rows) == pairs * 2
    assert len({row["accession"] for row in rows}) == pairs * 2
    assert not (Path(__file__).resolve().parents[1] / "examples" / alias).exists()
