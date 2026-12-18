"""Optional tests (release / workflow_dispatch)."""

from __future__ import annotations

import csv
import json
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

pytestmark = pytest.mark.optional

_REPO = Path(__file__).resolve().parents[1]


def test_toy_example_runs_and_beats_hard_colouring() -> None:
    """examples/toy/run.py exits cleanly and improves L1 over the hard colouring."""
    proc = subprocess.run(
        [sys.executable, str(_REPO / "examples" / "toy" / "run.py")],
        capture_output=True,
        text=True,
        check=True,
    )
    payload = json.loads(proc.stdout)
    assert payload["status"] == "ok"
    assert payload["ok"] is True
    assert payload["method"] == "gated_neighbour"
    assert payload["beats_initial"] is True
    assert payload["resolved_l1"] < payload["initial_l1"]


def test_committed_samovar10_summary_matches_hypothesis_manifests() -> None:
    """Committed benchmark/summary tables agree with per-hypothesis samovar10 metrics.yaml."""
    summary_dir = _REPO / "benchmark" / "summary"
    with (summary_dir / "metrics.tsv").open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert len(rows) == 17
    versus_rows = yaml.safe_load((summary_dir / "versus_initial.yaml").read_text(encoding="utf-8"))
    versus = {row["hypothesis"]: row for row in versus_rows}
    by_name = {row["hypothesis"]: row for row in rows}
    init_l1 = float(by_name["initial_colouring"]["l1"])
    init_f1 = float(by_name["initial_colouring"]["f1"])

    for row in rows:
        name = row["hypothesis"]
        manifest = yaml.safe_load(
            (_REPO / "benchmark" / name / "samovar10" / "metrics.yaml").read_text(encoding="utf-8")
        )
        assert float(row["l1"]) == pytest.approx(float(manifest["metrics"]["l1"]))
        assert float(row["f1"]) == pytest.approx(float(manifest["metrics"]["f1"]))
        if name != "initial_colouring":
            expected_beats = float(row["l1"]) < init_l1 and float(row["f1"]) > init_f1
            assert versus[name]["beats_initial"] is expected_beats
