# MetaMalevich <img src="metaMalevich.png" align="right" width="100" alt="MetaMalevich logo">

[![Tests](https://github.com/dsmutin/metaMalevich/actions/workflows/required-tests.yml/badge.svg)](https://github.com/dsmutin/metaMalevich/actions/workflows/required-tests.yml)
[![License](https://img.shields.io/github/license/dsmutin/metaMalevich)](LICENSE)

**MetaMalevich refines taxonomic assignments on an assembly graph and estimates each taxon's share of the assembled bases.**

[MetaMetro](https://github.com/dsmutin/MetaMetro) supplies the graph and classifier calls. A unitig can carry several taxids. MetaMalevich combines the selected calls, uses neighbouring unitigs to revise uncertain assignments and splits each unitig's length across its predicted taxa.

[![Two classifiers contribute to a unitig. Neighbour evidence changes its weights before its bases enter the profile.](figures/workflow.png)](figures/workflow.svg)

## Installation

```bash
git clone --recurse-submodules https://github.com/dsmutin/metaMalevich.git
cd metaMalevich
conda env create -f environment.yml
conda activate metamalevich
```

Run `python -m metamalevich` for a [three-node check](examples/toy/).

## Quick start

Set `BENCH` to an existing MetaMetro bench directory containing Kraken2 colours.

```bash
metamalevich predict --metametro-bench "$BENCH" --colouring kraken2 -o profile.json
```

Add `--colouring metax` or `--colouring kaiju` if those layers are present. Open `profile.json` for per-unitig `assignments` and `profile_fractions`. Taxid 0 accounts for unclassified bases.

[Commands](docs/cli.md) · [Wiki](https://github.com/dsmutin/metaMalevich/wiki) · [Manifesto](MANIFESTO.md) · [Contributing](CONTRIBUTING.md)
