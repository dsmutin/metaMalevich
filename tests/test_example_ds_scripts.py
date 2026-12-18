"""Mandatory checks that example ds analysis scripts accept --work and pass --help."""

from __future__ import annotations

import importlib.util
import subprocess
import sys
from pathlib import Path

import pytest

pytestmark = pytest.mark.mandatory

ROOT = Path(__file__).resolve().parents[1]
DS_SCRIPTS = sorted((ROOT / "examples").glob("*/ds/*.py"))


def _load_module(rel: str):
    path = ROOT / rel
    spec = importlib.util.spec_from_file_location(f"ds_test_{path.stem}", path)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_ds_scripts_list_is_non_empty() -> None:
    """At least the committed example ds analysis scripts are discovered."""
    assert len(DS_SCRIPTS) >= 15


@pytest.mark.parametrize("script", DS_SCRIPTS, ids=lambda p: str(p.relative_to(ROOT)))
def test_ds_script_help_mentions_work_flag_and_env(script: Path) -> None:
    """Every example ds script responds to --help with --work and METAMALEVICH_EXAMPLE_WORK."""
    proc = subprocess.run(
        [sys.executable, str(script), "--help"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr
    assert "--work" in proc.stdout
    assert "METAMALEVICH_EXAMPLE_WORK" in proc.stdout


def test_ds_scripts_resolve_work_override_for_direct_and_parent_dirs(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Single- and multi-dataset ds scripts honour --work and METAMALEVICH_EXAMPLE_WORK."""
    direct = tmp_path / "direct_work"
    direct.mkdir()
    parent = tmp_path / "parent_root"
    (parent / "low75" / "work").mkdir(parents=True)
    (parent / "heldout_genera" / "work").mkdir(parents=True)
    (parent / "high100" / "work").mkdir(parents=True)

    # Multi-dataset Pattern B
    mod_b = _load_module("examples/low75/ds/edge_4mer.py")
    assert mod_b._parse_args(["--work", str(direct)]).work == direct
    monkeypatch.setattr(mod_b, "_WORK_OVERRIDE", direct)
    assert mod_b._work_dir(ROOT / "examples" / "low75") == direct
    monkeypatch.setattr(mod_b, "_WORK_OVERRIDE", parent)
    assert mod_b._work_dir(ROOT / "examples" / "low75") == parent / "low75" / "work"

    # Multi-dataset Pattern C (also verifies main docstring was preserved)
    mod_c = _load_module("examples/heldout_genera/ds/analyze.py")
    assert mod_c.main.__doc__ and "samovar10" in mod_c.main.__doc__
    monkeypatch.setattr(mod_c, "_WORK_OVERRIDE", direct)
    assert mod_c._dataset_work("heldout_genera") == direct
    monkeypatch.setattr(mod_c, "_WORK_OVERRIDE", parent)
    assert mod_c._dataset_work("heldout_genera") == parent / "heldout_genera" / "work"

    # Single-dataset Pattern A: verify main(["--work", ...]) sets WORK for direct and parent dirs
    mod_a = _load_module("examples/high100/ds/score_family.py")
    assert mod_a._parse_args(["--work", str(direct)]).work == direct
    monkeypatch.delenv("SAMOVAR_SRC", raising=False)
    with pytest.raises(SystemExit):
        mod_a.main(["--work", str(direct)])
    assert mod_a.WORK == direct
    with pytest.raises(SystemExit):
        mod_a.main(["--work", str(parent)])
    assert mod_a.WORK == parent / "high100" / "work"
    monkeypatch.setenv("METAMALEVICH_EXAMPLE_WORK", str(parent))
    mod_a_env = _load_module("examples/high100/ds/score_family.py")
    assert mod_a_env.WORK == parent / "high100" / "work"
