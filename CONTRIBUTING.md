# Contributing to metamalevich

All development follows this guide. Project rules require it (`follow-contributing`).

English is required for every public function, class, module, CLI flag, data file, and user-facing document. Other languages or missing documentation are not allowed.

## Architecture

```
src/metamalevich/
  __init__.py, __main__.py   package version (VERSION) and module entry point
  cli.py                     CLI (`metamalevich`, `bench`, `solve`)
  hybrid.py                  one vote on prepared symmetric similarities and NCBI parent links
  predict.py                 prediction from existing MetaMetro classifier layers
  baseline.py, toy.py        three-node toy pipeline (`status`, `ok`, `input_path`)
  bench.py                   samovar10 benchmark runner, caching, and hypothesis registry
  solve.py                   MetaMetro bench build + colouring + resolver + gold metrics
  compare.py                 reproducible resolver comparison against raw Kraken 2 baseline
  community_solve.py         colour an existing community FASTG with MetaMetro and score origin-genome gold
  bridge.py, tocumg.py       MetaMetro CFA / CDBG / ToCUMG integration
  colourings_used.py         colourings_used records (name, namespace, variant, parameters, source, status, colour ids)
  native.py                  on-demand C++ compilation (`cpp/kraken_count.cpp`, `cpp/kmer_knn.cpp`)
  taxonomy.py, tables.py     NCBI TAXDUMP / Kraken report parsing and TSV helpers
  evidence.py, aggregate.py  multi-label node evidence graph and aggregations
  read_map.py                read-to-node alignment counts for assigned_reads
  reprofile.py, evaluate.py  length-weighted profiles and benchmark metrics
  plots.py                   Altair benchmark charts
  flip.py, edge_cut.py       line-graph flip and edge-cut helpers
  resolve.py                 core resolver dispatch (`hard`, `probability_sum`, `gated_neighbour`, `bayesian_edge`)
  leakage.py, leakage_guard.py, label_drop.py, confident_lock.py, unanimous_rescue.py,
  genus_plurality.py, margin_mixture.py
                             standalone graph and decision resolvers
  composition_genus.py       4-mer cosine genus-transfer helper (legacy bench)

tests/          mandatory (`-m mandatory`) and optional pytest suites
examples/       three-node smoke test only, community pins live in MetaMetro
cpp/            C++ sources (`kraken_count.cpp`, `kmer_knn.cpp`)
recipe/         conda-build recipe (`meta.yaml`)
docs/           historical audit snapshots and data-preparation reports
```

The wiki is not in this tree. It is [dsmutin/metaMalevich.wiki](https://github.com/dsmutin/metaMalevich/wiki), cloned beside this repository as `metaMalevich.wiki`.

Keep documented return keys and public contracts in sync with the wiki page `Contracts` and the mandatory tests.

## Testing architecture

| Kind | Marker | Command | When |
|------|--------|---------|------|
| Required | `mandatory` | `pytest -m mandatory` | every commit; GitHub Action `required-tests` |
| Optional | `optional` | `pytest` (all) | release, workflow_dispatch, or an edit of Action `full-tests` |
| Light examples | — | `examples/*/run.py` | full CI. `examples/toy/run.py` is the one in this tree |
| MetaMetro solve | — | `python -m metamalevich solve --bench bubble_strain_2 --bench synthetic_reads_2 --bench phage_10` | full CI. In-process benches have no pinned Kraken2 output (toy sequences), so they are skipped with a reason; with `--kraken-output` and `--taxdump` they are solved by `--resolver` (default `genus_plurality`), which writes `assignments.tsv`, `profile.tsv`, and `metrics` (species primary by default, `--rank` selects genus, species, or family; genus, species, and family are all reported; lineage (gold, a descendant, or an ancestor not above genus; descendant hits and ancestor calls above genus counted apart, and ancestor calls above genus are not lineage hits); and unresolved, each with its denominator; genus and species also give precision over resolved calls, recall and F1; plus the exact-taxid scores (#1173); null with a reason when gold is missing or not taxon ids). CI installs MEGAHIT and SAMOVAR, runs `metametro benchfetch phage_10`, and fails unless the `phage_10` row (found by `canonical_name`) is built and solved with no `colourings_skipped`, `identity_match` true, species hits > 0, and genus value >= species value; it prints that row even when solve fails and uploads the solve JSON as an artifact. A built bench missing a requested colouring makes the run not ok (exit 1). `phage_10` has a MetaMetro Kraken2 pin, so it is not skipped for want of Kraken2 input. It is assembled only when MetaMetro's checks pass (pinned genomes, samovar, MEGAHIT), and then uses `--taxdump`/`TAXDUMP`, or else the TAXDUMP MetaMetro pins beside the Kraken2 pin; otherwise it records its contract and lists MetaMetro's errors in `missing`, and the run is not ok (exit 1) even when other benches were skipped or solved |
| Communities | — | `examples/*/run_example.py` | not in CI; they download, classify, and assemble |

Do not mark a contract test `optional`. Optional tests are slow, extra, or nice-to-have.

After **any new feature**, run the **mandatory** suite (and toy if the CLI changed) before you stop.

## Benchmark truth

Abundance and read-level scores use the taxon id assigned to each read before the metagenome was generated. That record is the simulation design: an abundance table, a per-read taxon column, or the samovar10 manifest that names one FASTQ per origin genome. A mock taxon, a Kraken2 or Kaiju call, or a taxon inferred after assembly (minimap2, blobtools) is not the truth. If that pre-generation label is missing, stop.

The same id may be attached to a contig for a node score. The attachment does not invent a taxon.

## No simulated-taxon leakage

The simulated taxon id is a score label. It stays out of the graph a resolver or a GCN trains or predicts on: node features, edge features, node colours, and edge colours. A table written after inference may store the id beside the prediction. That table is not an input.

On a MetaMetro CGT, colours stay on the colour mask and labels stay on `node_labels`. Colours are not copied into the feature matrix. The archived `low75/ds/colour_features.py` fits a logistic model on minimap-derived genus truth. Do not copy that supervision into the graph colouring or into a GCN.

## Feature checklist (`todo.md`)

Track work in `todo.md` (checkboxes). One line per feature or fix. Check it off only when mandatory tests pass. This is a **feature list**, not a `/do` analysis graph.

## Versioning

Edit **only** `VERSION`. Everything else reads it.

Starting value: `0.0.1`.

| Change | Bump |
|--------|------|
| New feature | **minor** (`0.0.1` → `0.1.0`) |
| Fix or update of an existing feature | **patch** (`0.1.0` → `0.1.1`) |
| Release | **major** (`0.1.1` → `1.0.0`) |

## Install (conda only)

```bash
git clone --recurse-submodules https://github.com/dsmutin/metaMalevich
cd metaMalevich
conda env create -f environment.yml
conda activate metamalevich
python -m metamalevich --version
```

`python -m metamalevich` is the working launch. The `environment.yml` editable install also puts the `metamalevich` console script in the environment. A bare `metamalevich` command is not on `PATH` until that environment is active.

`metametro` ([dsmutin/MetaMetro](https://github.com/dsmutin/MetaMetro)) is a required dependency with an exact version in both `pyproject.toml` and `recipe/meta.yaml`. Because `metametro` is not published on PyPI or conda-forge, `environment.yml` installs it from the `external/MetaMetro` submodule before installing `metamalevich`. For a standalone `pip install .`, install `external/MetaMetro` first; for `conda-build`, provide a local or channel `metametro` package built from the pinned submodule commit. Change the version pin in `pyproject.toml`, `recipe/meta.yaml`, and the submodule commit together; `tests/test_paths.py` checks that they match. Benches and colouring methods are implemented there. Example scripts that walk NCBI read `TAXDUMP` and `SAMOVAR_SRC`. If either is unset, they stop.

## GitHub

Push to `origin` only after the related pytest passes. Never force-push or rewrite pushed history unless the human explicitly asks. CI runs on GitHub after the push; fix a red job in a new commit.

## Benchmarks

Do not add a new benchmark or pinned community in this repository. Add it in MetaMetro (`metametro benchbuild`) and open a pull request there. `examples/*/run_example.py` only forwards to that generator.

Do not hard-code a machine path. Use the MetaMetro bench directory, or a CLI argument. If it is missing, stop.

Do not mock a benchmark graph, a taxonomy label, or a metric. A tiny graph that exists only inside a test file stays in that test. Example assembly graphs are MEGAHIT FASTG files, not substitutes.

Do not copy an evaluation target into graph features, colours, or any file a model reads as input. Ground truth stays in `ground_truth/` and is used only by the scorer. A table written after inference may store the id beside the prediction. That table is not an input.

## Colourings

Do not add a new colouring method in this repository. Add it in MetaMetro and open a pull request there. Resolvers (gated neighbour, decaying leakage as inference) stay here; they consume colours, they do not invent a palette.

Do not mock a colouring. Kraken2 and Kaiju colours come from those tools on a MetaMetro graph, or from a MetaMetro bench that already applied them.

Check that a selected colouring exists on the current ToCUMG (`manifest.yaml` / `metametro benchbuild --list-colourings`). If it is missing, stop.

Use MetaMetro to pick layers:

```bash
python -m metamalevich --metametro-bench path/to/bench --colouring kraken2 --colouring decaying
```

Strong100 and the samovar10 bundles are prebuilt. They are not generators to copy into MetaMetro.

Open exception (#325 / CAM1-83): `bench` and `pipeline` on `samovar10` (`bench.py`) still read `samovar10/kraken2/whole_contig.output` directly with `cpp/kraken_count`, build their own `taxon` palette, and ignore `--colouring` until migrated to MetaMetro ToCUMG layers and re-scored.

## Citations

Add a `.bib` entry in `cite/` only for tools this package actually integrates. Do not invent papers.
