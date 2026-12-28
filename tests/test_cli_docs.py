"""CLI reference documents every CLI flag printed by the parser."""

from __future__ import annotations

from pathlib import Path

import pytest

from metamalevich.cli import main

pytestmark = pytest.mark.mandatory

ROOT = Path(__file__).resolve().parents[1]


def test_reference_lists_every_cli_flag(capsys: pytest.CaptureFixture[str]) -> None:
    """Each option string from --help appears in the linked command reference."""
    with pytest.raises(SystemExit) as caught:
        main(["--help"])
    assert caught.value.code == 0
    help_text = capsys.readouterr().out
    with pytest.raises(SystemExit) as prediction:
        main(["predict", "--help"])
    assert prediction.value.code == 0
    help_text += capsys.readouterr().out
    assert "(docs/cli.md)" in (ROOT / "README.md").read_text(encoding="utf-8")
    readme = (ROOT / "docs" / "cli.md").read_text(encoding="utf-8")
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
def test_todo_bench_colouring_honesty() -> None:
    """todo.md must not mark MetaMetro ToCUMG colouring done while bench.py runs kraken_counts."""
    bench_src = (ROOT / "src/metamalevich/bench.py").read_text(encoding="utf-8")
    todo_text = (ROOT / "todo.md").read_text(encoding="utf-8")
    prefix = "Colourings come from MetaMetro ToCUMG namespaces (`--colouring`)"
    matching = [line for line in todo_text.splitlines() if prefix in line]
    assert len(matching) == 1
    if "kraken_counts(" in bench_src:
        assert matching[0].startswith("- [ ] "), matching[0]
        assert "samovar10" in matching[0]
        assert "cpp/kraken_count" in matching[0]
