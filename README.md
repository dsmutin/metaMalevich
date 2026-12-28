# MetaMalevich <img src="metaMalevich.png" align="right" width="100" alt="MetaMalevich logo">

[![Tests](https://github.com/dsmutin/metaMalevich/actions/workflows/required-tests.yml/badge.svg?branch=master)](https://github.com/dsmutin/metaMalevich/actions/workflows/required-tests.yml)
[![License](https://img.shields.io/github/license/dsmutin/metaMalevich)](LICENSE)

**MetaMalevich combines classifier calls on an assembly graph to estimate each taxon's share of the assembled bases.**

[MetaMetro](https://github.com/dsmutin/MetaMetro) supplies the graph and classifier layers. Each classifier with evidence on a unitig gets one vote. A unitig can support several taxa. By default, MetaMalevich refines uncertain calls using assembly links and weights the final probabilities by unitig length.

[![MetaMetro layers feed a pool of taxonomic evidence. The optional hybrid method uses sequence neighbours before profile calculation.](figures/workflow.png)](figures/workflow.svg)

## Installation

```bash
git clone --recurse-submodules https://github.com/dsmutin/metaMalevich.git
cd metaMalevich
conda env create -f environment.yml
conda activate metamalevich
```

Run `python -m metamalevich` for a [three-node check](examples/toy/).

## Quick start

Set `BENCH` to a MetaMetro directory with a coloured `cdbg/`. Check which layers are available, then select the ones you want.

```bash
metamalevich --metametro-bench "$BENCH"
metamalevich predict --metametro-bench "$BENCH" \
    --colouring kraken2 --colouring kaiju --colouring metax -o profile.json
```

Omit layers you do not have. In `profile.json`, `assignments` gives probabilities per unitig and `profile_fractions` gives the assembled fraction per taxid. Taxid 0 retains unclassified bases.

[Input](https://github.com/dsmutin/metaMalevich/wiki/Pipeline) · [Prediction rules](https://github.com/dsmutin/metaMalevich/wiki/Resolution) · [Commands](docs/cli.md) · [Wiki](https://github.com/dsmutin/metaMalevich/wiki) · [Manifesto](MANIFESTO.md)
