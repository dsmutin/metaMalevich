"""The example tool environment pins exact versions and a Samovar commit."""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

pytestmark = pytest.mark.mandatory

ROOT = Path(__file__).resolve().parents[1]
PINS = (
    "megahit=1.2.9=haf24da9_8",
    "minimap2=2.31=h118bc1c_0",
    "kraken2=2.0.7_beta=pl526h2d50403_0",
    "kaiju=1.10.1=h5ca1c30_3",
    "insilicoseq=2.0.1=pyh7cba7a3_0",
    "snakemake=9.12.0=hdfd78af_0",
    "ncbi-datasets-cli=18.36.0=ha770c72_0",
)
SAMOVAR_SHA = "d6bb8246f9e31c7890f4393aa92bc7e0aa53d593"


def test_example_environment_pins_tools_and_samovar_commit() -> None:
    """environment-examples.yml pins every example tool, and the Samovar SHA is recorded."""
    spec = yaml.safe_load((ROOT / "environment-examples.yml").read_text(encoding="utf-8"))
    assert spec["channels"] == ["conda-forge", "bioconda", "nodefaults"]
    assert list(spec["dependencies"]) == list(PINS)
    text = (ROOT / "environment-examples.yml").read_text(encoding="utf-8")
    assert "https://github.com/ctlab/samovar.git" in text
    assert SAMOVAR_SHA in text
    readme = (ROOT / "examples" / "heldout_genera" / "README.md").read_text(encoding="utf-8")
    assert "environment-examples.yml" in readme
    assert SAMOVAR_SHA in readme
    assert "git@github.com:ctlab/samovar.git" not in readme
