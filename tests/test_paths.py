"""Mandatory checks that installs do not depend on this machine."""

from __future__ import annotations

import re
from importlib import metadata
from pathlib import Path

import pytest

from metamalevich.native import tool_source

pytestmark = pytest.mark.mandatory


def test_default_dataset_is_samovar10_only() -> None:
    """samovar10_ont1b repeats samovar10 and is not scored again."""
    from metamalevich.bench import DATASETS

    assert list(DATASETS) == ["samovar10"]


def test_tool_source_finds_the_repository_sources() -> None:
    """C++ sources ship with the repository, not only with one checkout path."""
    source = tool_source("kraken_count")
    assert source.name == "kraken_count.cpp"
    assert source.is_file()


def test_installed_metametro_matches_the_pin() -> None:
    """MetaMetro is a declared dependency with an exact version, and the installed one matches it."""
    requirements = [req for req in metadata.requires("metamalevich") or [] if req.startswith("metametro")]
    assert len(requirements) == 1
    pinned = re.fullmatch(r"metametro==(\S+)", requirements[0].replace(" ", ""))
    assert pinned, requirements[0]
    assert metadata.version("metametro") == pinned.group(1)



def test_recipe_declares_matching_metametro_and_imports() -> None:
    """recipe/meta.yaml pins the same metametro version and imports the MetaMetro-backed modules."""
    import yaml

    requirements = [req for req in metadata.requires("metamalevich") or [] if req.startswith("metametro")]
    pinned = re.fullmatch(r"metametro==(\S+)", requirements[0].replace(" ", ""))
    assert pinned
    expected_version = pinned.group(1)

    recipe_path = Path(__file__).resolve().parents[1] / "recipe" / "meta.yaml"
    cleaned = "\n".join(
        line
        for line in recipe_path.read_text(encoding="utf-8").splitlines()
        if not line.lstrip().startswith("{%") and "{{ version }}" not in line
    )
    recipe = yaml.safe_load(cleaned)
    run_deps = recipe["requirements"]["run"]
    assert f"metametro {expected_version}" in run_deps
    imports = set(recipe["test"]["imports"])
    assert {"metamalevich", "metamalevich.bench", "metamalevich.tocumg", "metamalevich.solve"} <= imports


def test_toy_readme_matches_toy_output() -> None:
    """examples/toy/README.md documents the actual JSON produced by examples/toy/run.py."""
    import json
    import subprocess
    import sys

    root = Path(__file__).resolve().parents[1]
    proc = subprocess.run(
        [sys.executable, str(root / "examples" / "toy" / "run.py")],
        capture_output=True,
        text=True,
        check=True,
    )
    payload = json.loads(proc.stdout)
    readme = (root / "examples" / "toy" / "README.md").read_text(encoding="utf-8")
    assert payload["status"] == "ok"
    assert '"status": "ok"' in readme
    assert '"status": "baseline"' not in readme
    assert f'"method": "{payload["method"]}"' in readme


def test_contributing_architecture_lists_all_package_modules() -> None:
    """CONTRIBUTING.md Architecture mentions every Python module under src/metamalevich/."""
    root = Path(__file__).resolve().parents[1]
    contrib = (root / "CONTRIBUTING.md").read_text(encoding="utf-8")
    modules = sorted(p.name for p in (root / "src" / "metamalevich").glob("*.py"))
    missing = [name for name in modules if name not in contrib]
    assert missing == [], f"modules missing from CONTRIBUTING.md: {missing}"


def test_no_stale_probability_sum_only_hypothesis_claim() -> None:
    """Committed RESULTS and audit docs do not claim probability_sum is the only beats_initial hypothesis."""
    for rel in (
        "docs/historical-communities.md",
        "docs/audit-kraken-colouring.md",
    ):
        text = (Path(__file__).resolve().parents[1] / rel).read_text(encoding="utf-8")
        assert "is the only hypothesis" not in text, rel
        assert "genus_plurality" in text, rel


def test_no_optional_placeholder_or_missing_vignettes_refs() -> None:
    """tests/test_optional.py has real assertions and no file references missing vignettes/."""
    root = Path(__file__).resolve().parents[1]
    optional_text = (root / "tests" / "test_optional.py").read_text(encoding="utf-8")
    assert "test_optional_placeholder" not in optional_text
    assert "assert " in optional_text
    for rel in (".github/workflows/full-tests.yml", "CONTRIBUTING.md"):
        assert "vignettes/" not in (root / rel).read_text(encoding="utf-8"), rel


def test_archive_distinguishes_base_and_enriched_example_reports() -> None:
    """The archive states that *_enriched examples report ds/score.py neighbour/4-mer scores, not the 17 hypotheses."""
    readme = (Path(__file__).resolve().parents[1] / "docs" / "historical-communities.md").read_text(encoding="utf-8")
    assert "Example communities report the same hypotheses" not in readme
    assert "ds/score.py" in readme
    for name in ("low75_enriched", "low75half_enriched", "high100_enriched", "half100half_enriched"):
        assert name in readme


def test_samovar10_changed_nodes_table_matches_committed_assignments() -> None:
    """RESULTS.md records exact samovar10 changed-node counts vs probability_sum and explains 0-node no-ops."""
    import csv

    root = Path(__file__).resolve().parents[1]
    bench = root / "benchmark"

    def _load(name: str) -> dict[str, tuple[int, float]]:
        with (bench / name / "samovar10" / "node_assignments.tsv").open(encoding="utf-8") as handle:
            return {
                row["node_id"]: (int(row["taxon_id"]), float(row["probability"]))
                for row in csv.DictReader(handle, delimiter="\t")
            }

    base = _load("probability_sum")
    results_md = (root / "docs" / "historical-communities.md").read_text(encoding="utf-8")
    for hyp_dir in sorted(bench.iterdir()):
        if hyp_dir.name == "summary" or not hyp_dir.is_dir():
            continue
        cur = _load(hyp_dir.name)
        changed_any = sum(1 for k in base if cur[k] != base[k])
        changed_tax = sum(1 for k in base if cur[k][0] != base[k][0])
        changed_prob = sum(1 for k in base if cur[k][1] != base[k][1])
        expected_row = f"| `{hyp_dir.name}` | {changed_any} | {changed_tax} | {changed_prob} |"
        assert expected_row in results_md, expected_row
    assert "exact no-ops on `samovar10`" in results_md
