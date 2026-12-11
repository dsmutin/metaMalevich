"""Mandatory: CLI entry works."""

from __future__ import annotations

import json

import pytest

from metamalevich.cli import main

pytestmark = pytest.mark.mandatory


def test_cli_version(capsys: pytest.CaptureFixture[str]) -> None:
    """--version prints the package version."""
    assert main(["--version"]) == 0
    out = capsys.readouterr().out.strip()
    assert out


def test_cli_baseline_stdout(capsys: pytest.CaptureFixture[str]) -> None:
    """Default CLI run prints JSON with baseline status."""
    assert main([]) == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["status"] == "ok"
    assert payload["ok"] is True
    assert payload["beats_initial"] is True


def test_cli_bench_passes_max_nodes_to_run_benchmark(monkeypatch, tmp_path) -> None:
    """#556: CLI --max-nodes reaches bench.run_benchmark."""
    import metamalevich.bench as bench_mod
    from metamalevich.cli import main

    seen = {}

    def fake_run_benchmark(data_root, names, output, intermediate=None, *, max_nodes=2000):
        seen["max_nodes"] = max_nodes
        return {"ok": True, "n_rows": 0, "beats": []}

    monkeypatch.setattr(bench_mod, "run_benchmark", fake_run_benchmark)
    code = main(["bench", "--data-root", str(tmp_path), "--max-nodes", "3500", "-o", str(tmp_path / "out.json")])
    assert code == 0
    assert seen["max_nodes"] == 3500
