"""Mandatory checks for length-weighted profiles."""

from __future__ import annotations

import pytest

from metamalevich.reprofile import _partition, profile_nodes
from metamalevich.taxonomy import parse_kraken_report

pytestmark = pytest.mark.mandatory

REPORT = """\
100.00\t2\t0\tR\t1\troot
100.00\t2\t0\tS\t10\t  speciesA
"""


def test_unclassified_mass_is_counted_once() -> None:
    """Taxon 0 and the residual probability are the same unclassified bases."""
    taxonomy = parse_kraken_report(REPORT, source="toy", version="toy")
    rows, summary = profile_nodes({"n": {0: 0.25, 10: 0.75}}, {"n": 100}, taxonomy)
    assert summary["unclassified_bases"] == pytest.approx(25)
    assert summary["unclassified_fraction"] == pytest.approx(0.25)
    assert rows[0]["assigned_bases"] == pytest.approx(75)
    assert rows[0]["relative_abundance"] == pytest.approx(0.75)


def test_empty_distribution_is_unclassified() -> None:
    """A node with no colours contributes its whole length once."""
    taxonomy = parse_kraken_report(REPORT, source="toy", version="toy")
    rows, summary = profile_nodes({"n": {}}, {"n": 40}, taxonomy)
    assert rows == []
    assert summary["unclassified_bases"] == pytest.approx(40)


def test_argmax_taxon_zero_is_partitioned_as_shared_with_zero_mass_unclassified() -> None:
    """Taxon 0 at 0.7 with another taxon at 0.3 partitions as shared; taxon 0 stays unclassified."""
    taxonomy = parse_kraken_report(REPORT, source="toy", version="toy")
    dist = {0: 0.7, 10: 0.3}
    assert _partition(dist) == "shared"
    rows, summary = profile_nodes({"n": dist}, {"n": 100}, taxonomy)
    assert summary["unclassified_bases"] == pytest.approx(70)
    assert summary["unclassified_fraction"] == pytest.approx(0.7)
    assert len(rows) == 1
    assert rows[0]["taxon_id"] == 10
    assert rows[0]["assigned_bases"] == pytest.approx(30)
    assert rows[0]["shared_bases"] == pytest.approx(30)
    assert rows[0]["unique_bases"] == pytest.approx(0)
    assert rows[0]["ambiguous_bases"] == pytest.approx(0)
