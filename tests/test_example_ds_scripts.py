"""Mandatory checks that example ds analysis scripts accept --work and pass --help."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

pytestmark = pytest.mark.mandatory

ROOT = Path(__file__).resolve().parents[1]
DS_SCRIPTS = sorted((ROOT / "examples").glob("*/ds/*.py"))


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
