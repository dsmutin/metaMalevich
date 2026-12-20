"""README documents every CLI flag printed by the parser."""

from __future__ import annotations

from pathlib import Path

import pytest

from metamalevich.cli import main

pytestmark = pytest.mark.mandatory

ROOT = Path(__file__).resolve().parents[1]


def test_readme_lists_every_cli_flag(capsys: pytest.CaptureFixture[str]) -> None:
    """Each option string from --help appears in the README flag table."""
    with pytest.raises(SystemExit) as caught:
        main(["--help"])
    assert caught.value.code == 0
    help_text = capsys.readouterr().out
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    flags = []
    for line in help_text.splitlines():
        stripped = line.strip()
        if stripped.startswith("-"):
            flags.extend(part.strip(",") for part in stripped.split() if part.startswith("-"))
    missing = [flag for flag in flags if f"`{flag}`" not in readme and f"{flag}`" not in readme and f"`{flag}," not in readme]
    assert missing == []
    assert "`-h`" in readme
    assert "run_pipeline" in readme
    assert "python -m metamalevich" in (ROOT / "CONTRIBUTING.md").read_text(encoding="utf-8")
