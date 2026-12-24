"""Mandatory: colourings_used manifest source and edge_average parameter tests (#199, #1372)."""

from __future__ import annotations

from importlib import metadata
import json
from pathlib import Path

import pytest
import yaml

from metamalevich.cli import main
from metamalevich.colourings_used import (
    describe_colourings,
    load_bench_manifest,
    manifest_parameters,
    manifest_source,
)

pytestmark = pytest.mark.mandatory


def test_colourings_used_source_comes_from_manifest_not_installed_metametro(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """#199/#1372: source version/commit in colourings_used come from manifest.yaml, not installed metametro."""
    from metametro.bench.build import build
    from metametro.formats.cfa.io import load_cfa

    installed_version = metadata.version("metametro")
    manifest_version = "0.99.9-from-manifest"
    manifest_commit = "deadbeef1234"
    assert manifest_version != installed_version

    # Unit checks on manifest_source fallbacks.
    assert manifest_source(
        {"metametro_version": manifest_version, "metametro_commit": manifest_commit},
        fallback_to_installed=True,
    ) == {"tool": "metametro", "version": manifest_version, "commit": manifest_commit}
    assert manifest_source({}, fallback_to_installed=False) == {
        "tool": "metametro",
        "version": None,
        "commit": None,
    }
    assert manifest_source({}, fallback_to_installed=True)["version"] == installed_version

    # End-to-end --metametro-bench run reading manifest.yaml from disk.
    probe = build("bubble_strain_2", outdir=tmp_path / "probe")
    cfa = load_cfa(probe.outdir / "cfa")
    kraken = tmp_path / "nodes.kraken"
    kraken.write_text(
        "\n".join(f"C\t{row['node_id']}\t562\t{len(cfa.sequences[row['node_id']])}\t562:50" for row in cfa.nodes)
        + "\n",
        encoding="utf-8",
    )
    built = build(
        "bubble_strain_2",
        outdir=tmp_path / "bench_custom_manifest",
        kraken_output=kraken,
        colourings=["kraken2"],
    )
    manifest_path = built.outdir / "manifest.yaml"
    manifest = yaml.safe_load(manifest_path.read_text(encoding="utf-8"))
    manifest["metametro_version"] = manifest_version
    manifest["metametro_commit"] = manifest_commit
    manifest_path.write_text(yaml.safe_dump(manifest, sort_keys=False), encoding="utf-8")

    code = main(
        [
            "--metametro-bench",
            str(built.outdir),
            "--colouring",
            "kraken2",
        ]
    )
    assert code == 0
    payload = json.loads(capsys.readouterr().out)
    assert len(payload["colourings_used"]) == 1
    entry = payload["colourings_used"][0]
    assert entry["name"] == "kraken2"
    assert entry["source"] == {
        "tool": "metametro",
        "version": manifest_version,
        "commit": manifest_commit,
    }
    assert entry["source"]["version"] != installed_version


def test_colourings_used_reads_edge_average_parameters_from_manifest(tmp_path: Path) -> None:
    """#199/#1372: edge_average parameters are read from manifest.yaml edge_colouring block."""
    bench_dir = tmp_path / "bench_edge_avg"
    bench_dir.mkdir()
    (bench_dir / "manifest.yaml").write_text(
        yaml.safe_dump(
            {
                "metametro_version": "0.37.0",
                "metametro_commit": "1c7198e",
                "edge_colouring": {
                    "mode": "weighted",
                    "threshold": 0.75,
                },
            },
            sort_keys=False,
        ),
        encoding="utf-8",
    )

    loaded = load_bench_manifest(bench_dir)
    assert loaded is not None

    # Full manifest values override defaults regardless of assume_defaults.
    expected = {"edge_colouring_mode": "weighted", "edge_colouring_threshold": 0.75}
    assert manifest_parameters("edge_average", loaded, assume_defaults=False) == expected
    assert manifest_parameters("edge_average", loaded, assume_defaults=True) == expected

    entries = describe_colourings(["edge_average"], manifest=loaded, assume_defaults=False)
    assert len(entries) == 1
    assert entries[0]["name"] == "edge_average"
    assert entries[0]["parameters"] == expected
    assert entries[0]["source"] == {
        "tool": "metametro",
        "version": "0.37.0",
        "commit": "1c7198e",
    }

    # Partial manifest: assume_defaults=False keeps only recorded keys, True fills missing default.
    partial_manifest = {"edge_colouring": {"threshold": 0.25}}
    assert manifest_parameters("edge_average", partial_manifest, assume_defaults=False) == {
        "edge_colouring_threshold": 0.25,
    }
    assert manifest_parameters("edge_average", partial_manifest, assume_defaults=True) == {
        "edge_colouring_mode": "average",
        "edge_colouring_threshold": 0.25,
    }

    # Absent edge_colouring block: None without defaults, default dict with assume_defaults=True.
    assert manifest_parameters("edge_average", {}, assume_defaults=False) is None
    assert manifest_parameters("edge_average", {}, assume_defaults=True) == {
        "edge_colouring_mode": "average",
        "edge_colouring_threshold": 0.5,
    }
