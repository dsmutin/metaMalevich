# metaMalevich <img src="metaMalevich.png" align="right" width="150" alt="metaMalevich logo">
### Taxonomic re-profiling on a coloured assembly graph

[![version](https://img.shields.io/badge/dynamic/yaml?url=https%3A%2F%2Fraw.githubusercontent.com%2Fdsmutin%2FmetaMalevich%2Fmaster%2FVERSION&query=%24&label=version&color=blue)](VERSION)
[![required tests](https://img.shields.io/github/actions/workflow/status/dsmutin/metaMalevich/required-tests.yml?branch=master&label=required%20tests)](https://github.com/dsmutin/metaMalevich/actions/workflows/required-tests.yml)
[![full tests](https://img.shields.io/github/actions/workflow/status/dsmutin/metaMalevich/full-tests.yml?branch=master&label=full%20tests)](https://github.com/dsmutin/metaMalevich/actions/workflows/full-tests.yml)
[![license](https://img.shields.io/github/license/dsmutin/metaMalevich)](LICENSE)
[![conda](https://img.shields.io/badge/conda-environment.yml-44A833?logo=anaconda&logoColor=white)](environment.yml)

metaMalevich re-profiles a metagenome after assembly. A k-mer classifier labels contigs, but those labels stay multi-label colours on the assembly graph until a named resolver turns them into one distribution per contig. The profile is the length-weighted sum of those distributions. The aim is a community profile closer to the simulated truth than the hard classifier call, at the taxonomic rank the community was built to test.

The Python package and the conda environment are named `metamalevich`. Concepts and the scored tables are in the [wiki](https://github.com/dsmutin/metaMalevich/wiki).

## How it works

1. Read whole-contig Kraken2 output. `cpp/kraken_count` sums `taxid:count` pairs. Counts at species or below roll to species. Genus-or-coarser k-mers and taxid 0 are dropped, not pushed onto child species. The hard colouring is a one-hot of the rolled Kraken call.
2. Build the graph the resolver is allowed to use. The `samovar10` bench rebuilds a canonical 4-mer cosine k-nearest-neighbour graph (`top_k=8`, `min_sim=0.15`) with `cpp/kmer_knn`. Example communities use the MEGAHIT assembly graph (`megahit_toolkit contig2fastg` on the kept `k<int>.contigs.fa`). That FASTG is the assembler edge list. A second graph, when one is built, is computed from those contig sequences and is labelled as such.
3. Store node colours and edge colours separately. An edge colour is the renormalized minimum of the two endpoint distributions. [MetaMetro](https://github.com/dsmutin/MetaMetro) writes the coloured graph as a CFA and then a CDBG. Topology is checked after colouring.
4. Run a named resolver. Each one returns a full distribution per node. Graph-free methods are the hard call, `probability_sum`, and LCA. Graph methods add an edge colour, a decaying neighbour signal, a line-graph flip, a logistic filter fit on pseudo-labels, and the lock, rescue, and mixture rules in `todo.md`. The library machine-learning method is that logistic filter. A GCN is not in this tree. Parameters are recorded with the hypothesis.
5. Write a length-weighted profile. Relative abundance is the share of contig bases. Coverage is not an input and is not a colour channel. Nodes are split into unique, shared, ambiguous, and unclassified. On `samovar10`, a hypothesis beats the hard colouring only when L1 falls and macro F1 rises. Base example communities (`heldout_genera`, `half_strains`, `low75`, `low75half`, `high100`, `half100half`) report the same 17 assembly hypotheses plus read-level Kraken2 and Kaiju baselines at the rank in the table below; the four `*_enriched` communities report read-level Kraken2/Kaiju baselines together with `k141`/`k21` FASTG neighbour-fill and 4-mer graph scores from `ds/score.py`.

```mermaid
%%{init: {'theme': 'base', 'themeVariables': { 'fontSize': '16px', 'fontFamily': 'arial', 'primaryColor': '#fff', 'primaryTextColor': '#000', 'primaryBorderColor': '#000', 'lineColor': '#000', 'secondaryColor': '#fff', 'tertiaryColor': '#fff'}}}%%
graph TD
    K[Kraken2 whole-contig output] --> C[Species k-mer colours]
    G[Assembly graph] --> E[Edge colours]
    C --> E
    E --> M[MetaMetro CFA / CDBG]
    M --> R[Named resolver]
    R --> P[Length-weighted profile]
```

## Method expectation

`todo.md` is the checklist. A checked row has code and a committed score. The `samovar10` manifests record `software_version: 0.4.1`; `VERSION` is newer, and that bench has not been regenerated since.

| Stage | In this tree |
|-------|----------------|
| Annotators alone | Kraken2 and Kaiju on the reads; contig hypotheses `initial_colouring`, `probability_sum`, `lca` |
| Edge colour | Renormalized minimum of the endpoint distributions; `edge_union`, `bayesian_edge`, `gated_neighbour` |
| Node k-mer composition | Canonical 4-mer cosine kNN on `samovar10`; example communities keep the MEGAHIT FASTG (`composition_genus` is registered in `bench.HYPOTHESES` at genus rank `G` and also used in `examples/*/ds/`) |
| Decaying neighbour signal | `leakage` |
| Line-graph flip | `leakage_flipped`, `label_drop_flipped`, `logistic_drop_flipped` |
| Logistic filter | `logistic_drop`, pseudo-labels from neighbour agreement |
| Bayesian reprofile | `bayesian_edge` |
| Further scored resolvers | `label_drop`, `confident_lock`, `unanimous_rescue`, `cut_then_leak`, `genus_plurality`, `margin_mixture` |
| Coverage weighting | `coverage_weighted` registered in `bench.HYPOTHESES` (`node_length * coverage`, via `reprofile.profile_nodes`) |
| Absent | GCN, GraphSAGE, GAT; path-aware resolution; read-to-graph reassignment |

Abundance scores are required to use the taxon id assigned to each read before simulation. The `samovar10` manifest `reads/simulation_manifest.tsv` names one FASTQ per origin genome; `bench.load_truth_abundance` counts those bases and maps each `genome_id` through `ground_truth/genome_to_taxonomy.csv`. A manifest that already has a `taxon_id` column is read as one row per read. Without a manifest, abundance falls back to `genome_to_taxonomy.csv`. The active source is recorded in `metrics.yaml`. Example node F1 uses minimap2. The simulated taxon id stays out of any GCN graph and its colours; no GCN is built. `examples/low75/ds/colour_features.py` fits a logistic model on minimap-derived genus truth, and that fit is not a graph colouring.

## Install

Conda is the supported install. Python dependencies and `gxx_linux-64` are pinned in `environment.yml`. The compiler builds `cpp/kraken_count` and `cpp/kmer_knn` on first use.

```bash
git clone --recurse-submodules https://github.com/dsmutin/metaMalevich
cd metaMalevich
conda env create -f environment.yml
conda activate metamalevich
```

`metametro` ([dsmutin/MetaMetro](https://github.com/dsmutin/MetaMetro)) is a required dependency with an exact version in `pyproject.toml`. `environment.yml` installs it from the `external/MetaMetro` submodule and then installs this package, both in editable mode. Colourings and `benchbuild` communities live there. MetaMetro's `full-tests` workflow runs `metametro benchbuild --all`. Details: [How to install](https://github.com/dsmutin/metaMalevich/wiki/How-to-install).

## Usage

```bash
python -m metamalevich --version
python -m metamalevich
python examples/toy/run.py
python -m metamalevich bench --data-root . --benchmark benchmark
python -m metamalevich solve --bench bubble_strain_2 --kraken-output kraken.tsv --taxdump "$TAXDUMP" --workdir solve_out
```

Run the CLI as `python -m metamalevich`. After `conda env create -f environment.yml`, the editable install also provides the `metamalevich` console script. With no command, the CLI calls `baseline.run_pipeline(None)` and prints the toy JSON. `run_pipeline(path)` is a library entry: `path` is the parent of `samovar10/`, not the `samovar10` directory itself.

| Command or flag | Default | Meaning |
|-----------------|---------|---------|
| `bench` | | Score `samovar10`. Uses only `samovar10`'s own Kraken palette; `--colouring` does not change it (until CAM1-83) |
| `pipeline` | | Same entry as `bench`. Uses only `samovar10`'s own Kraken palette; `--colouring` does not change it (until CAM1-83) |
| `solve` | | Build MetaMetro benches and resolve their colours. Requires at least one `--bench`. A `--colouring` list must include `kraken2`. |
| `-h`, `--help` | | Print this parser and exit |
| `--version` | | Print the version and exit |
| `-o`, `--output` | `-` | JSON summary path, or stdout |
| `--data-root` | `.` | Directory that contains `samovar10` |
| `--dataset` | every name in `DATASETS` | Dataset name; repeat to run several |
| `--benchmark` | `benchmark` | Directory for hypothesis outputs |
| `--intermediate` | `intermediate` | Reusable Kraken counts, k-mer edges, and ToCUMG files |
| `--max-nodes` | `2000` | Bench limit passed to `kmer_knn` |
| `--metametro-bench` | unset | MetaMetro benchbuild directory whose ToCUMG this run reads |
| `--colouring` | all layers, or the solve default set | `solve`: a MetaMetro colouring name to build; repeat. `--metametro-bench`: a colouring name or a namespace on the graph to keep. `bench` and `pipeline` ignore it: they use only `samovar10`'s own Kraken palette |
| `--bench` | unset | MetaMetro bench name for `solve`; repeat |
| `--execute` | off | Assemble an external MetaMetro bench |
| `--workdir` | a temporary directory | Directory for solve benchbuild output |
| `--kraken-db` | unset | Kraken2 database passed to MetaMetro `build()` |
| `--kraken-output` | unset | Kraken2 per-sequence output whose ids are CFA node ids |
| `--kaiju-db` | unset | Kaiju database passed to MetaMetro `build()` |
| `--kaiju-output` | unset | Kaiju per-sequence output whose ids are CFA node ids |
| `--metax-db` | `solve`: Metax database (`.mxi` or `metax_db.json`), passed to MetaMetro `build()` |
| `--metax-dmp-dir` | `solve`: NCBI taxdump directory for Metax, passed to MetaMetro `build()` |
| `--metax-output` | `solve`: Metax classification file (`.classify.txt.gz` or `.classify.txt`), passed to MetaMetro `build()` |
| `--resolver` | `genus_plurality` | `genus_plurality`, `gated_neighbour`, `probability_sum`, `hard`, or `path_consensus` |
| `--rank` | `species` | Primary solve gold rank: `genus`, `species`, `family`, or `deepest`. `deepest` scores each call at the deepest rank that call supports. |
| `--taxdump` | `$TAXDUMP` | NCBI TAXDUMP directory with `nodes.dmp` and `names.dmp` |
| `--community-work` | unset | Existing community `work/` directory. `solve` colours its MEGAHIT FASTG with MetaMetro and scores origin-genome gold |
| `--accessions` | `accessions.tsv` beside `--community-work` | Accession pin that maps each simulated genome to its taxid |

`python -m metamalevich solve --help` prints the same parser.

`solve --community-work DIR` colours an existing community assembly instead of rebuilding it. It reads `DIR/megahit/assembly.fastg`, paints MetaMetro `kraken2`, `composition_kmeans`, `decaying`, `coverage`, and `entropy`, and writes origin-genome gold from k-mer membership in `DIR/sim`. The accession pin supplies the taxid of each simulated genome. Gold stays under `ground_truth/` and is not a colour. `--accessions` defaults to `accessions.tsv` beside the work directory. Rank walks use Samovar `NCBITaxonomyParser.get_ancestor_by_rank`. `TAXDUMP` and `SAMOVAR_SRC` must be set; if either is unset, the command stops.

`solve` builds the named MetaMetro benches with MetaMetro's default colouring set (`build(colourings=None)`) and loads the `kraken2`, `composition_kmeans`, and `decaying` layers. With `--colouring`, MetaMetro builds exactly that set (#199), so a registered colouring outside the default set, such as `coverage` or `entropy`, is built instead of skipped, and a selected colouring that cannot run on the bench, or an unknown name, makes that bench an error row. Each built bench row, the summary, `solve/<bench>/metrics.json`, the run manifest `solve/<bench>/manifest.json`, the `solve --community-work` summary, and the `--metametro-bench` JSON record `colourings_used`; the manifest `manifest.yaml` inside the MetaMetro bench directory is written by MetaMetro and is not changed. `colourings_used` is a list of records, one per colouring: `name` (the MetaMetro colouring name), `namespace` (the colour-dictionary namespace, null for `as_built`), `variant` (the registered name; a variant of a colouring is registered under its own name), `method`, `parameters` (copied from MetaMetro's `manifest.yaml`, filled with MetaMetro's defaults in `solve`, or null in `--metametro-bench` when tunable parameters are not recorded in `manifest.yaml`), `source` (`tool: metametro` with `version` and `commit` from `manifest.yaml`, or `tool: metamalevich` with the `module`), `status` (`applied`, or `skipped` for a requested colouring the default build did not apply), and `n_colour_ids` (colour ids of that namespace in the colour dictionary; for `as_built`, all colour ids on the graph). Hypothesis `metrics.yaml` files record the same records for the single `taxon` palette that `export_tocumg` writes. A selected colouring that builds but writes no colours makes that bench an error row with the message, and the summary is printed. `solve` runs one resolver on the `kraken2` taxa: `--resolver genus_plurality` (default), `gated_neighbour`, `probability_sum`, `hard`, or `path_consensus`. `path_consensus` reads length-2 paths in the local subgraph. `kraken2` is the required taxonomic layer: its colour values are NCBI taxon ids, and each one must be in the NCBI TAXDUMP given by `--taxdump` or `TAXDUMP`. `--kraken-output`, `--kraken-db`, `--kaiju-output`, and `--kaiju-db` go to MetaMetro `build()` for every bench in the call; the ids in a Kraken2 output are CFA node ids. A bench has a Kraken2 input when one of those paths is given, or when MetaMetro pins a Kraken2 output for it (`metametro.bench.kraken_pin.kraken_pin`); MetaMetro then paints the layer from the pin. Only `phage_10` has a pin (Kraken2 2.17.2, `k2_viral_20261022`). A bench with no Kraken2 input is skipped with a reason; `bubble_strain_2` and `synthetic_reads_2` have toy sequences, so they will not get a pin. When neither `--taxdump` nor `TAXDUMP` is set, a bench painted from the pin uses the trimmed NCBI TAXDUMP MetaMetro pins beside it (`pinned_taxdump`; for `phage_10`, 80 taxa from `k2_viral_20261022`). A given TAXDUMP (`--taxdump`, then `TAXDUMP`) always wins. `--kraken-output` or `--kraken-db` disables the pin, so a TAXDUMP for that index must be given. Each bench row records `kraken2_input` (`given` or `metametro_pin`), `kraken_pin_index` when a pin is used, and `taxdump` with `taxdump_source` (`cli`, `env`, or `pin`), so a non-pinned TAXDUMP over pinned taxa is visible. The row also records `taxdump_path` (resolved, absolute) and `taxdump_sha256` (SHA-256 over `nodes.dmp` and `names.dmp`, each preceded by its file name and a NUL byte, and followed by a NUL byte); the summary records both for a `cli` or `env` TAXDUMP only. A MetaMetro pin that fails its checks (hash, missing file or TAXDUMP) turns only that bench into `build_status: error` with the message; the other benches keep their rows, and the summary is not ok. A MetaMetro `build()` failure (`ValueError`, `OSError`, `RuntimeError`) or an unexpected build status likewise becomes an error row (`MetaMetro build failed: ...`, `unexpected build status: ...`) for that bench only; an explicit `--kraken-output` with a broken pin stops the call with `MetaMetro Kraken2 pin for <bench> is invalid (...); pass --taxdump for your own index`. A failure after the build (a kraken2 taxon outside the TAXDUMP, a layer that colours no unitig) still stops the whole call. Each solved bench writes `solve/<bench>/assignments.tsv` (per-unitig argmax taxon and distribution) and `solve/<bench>/profile.tsv` (length-weighted profile; unresolved length is taxon 0) under `--workdir`; without `--workdir` they go to a temporary directory and only the JSON summary remains. After the resolver runs, `metrics` scores its argmax against the bench gold `taxon` labels from `ground_truth/` (MetaMetro `load_bench_gold`). Both are rolled up the TAXDUMP (#1173). Each metric has `hits`, `n` (labelled unitigs) and `value`: `species` (primary by default; the argmax rolls up to a gold species; a strain or other node below species rolls up to its species, a genus call never matches), `genus` (the argmax and the gold roll up to the same genus), `family` (same rollup at family), `lineage` (the argmax is a gold taxon, a descendant of gold, or an ancestor of gold that is not above genus; `lineage_descendant` counts the descendant hits, and `lineage_above_genus` counts only calls that did not earn a lineage hit and are ancestors of gold above genus, such as a family, class, or root call. A family call that is also a descendant of another gold label is a lineage hit and is not counted in `lineage_above_genus`), and `unresolved` (no call, a call outside the TAXDUMP, or a call with no genus at or above it). `genus` and `species` also carry `resolved` (calls at or below that rank), `precision` (hits / resolved), `recall` (= `value`), and `f1` (0 when resolved calls have no hit; null only when precision or recall is undefined, that is no resolved call or no labelled unitig). `exact` keeps the exact-taxid `accuracy_any`, `accuracy`, `precision`, `recall`, and `f1`, plus `l1` and `bray_curtis` of the length-weighted exact-taxon profile against gold. `profile_genus` scores the length-weighted genus profile against gold with `l1` (0 to 2), `bray_curtis` (0 to 1, equal to `l1 / 2` for two non-empty profiles), `pearson`, and `spearman`. Both profiles use the labelled unitigs only; gold splits a unitig's length equally among its labels, an unresolved unitig counts as taxon 0, and a call with no genus at or above it (or outside the TAXDUMP) is taxon 0 in `profile_genus`. The predicted `profile_genus` is restricted to the unitigs whose gold has a genus ancestor, the exact support of the gold genus profile. On `phage_10` (CI) `profile_genus` L1 is 0.192 and Bray-Curtis 0.096; `exact` L1 is 2.0. `profile_genus` is null, with `profile_genus_reason`, when no gold label has a genus ancestor. The lineage rule is gold, a descendant, or an ancestor not above genus. The primary solve rank is species by default and can be set with `--rank genus`, `--rank species`, or `--rank family`. The #1173 threshold on the scores is still pending. On `phage_10` genus recall is 79.5% (718/903), genus precision 99.3% (718/723), genus F1 0.883, and every exact score is 0. `solved` is true only when `metrics` is not null (#1194); the #1173 threshold on the scores is pending, so a bench whose scores are all 0 still counts as solved. Each built row also records `colourings` in MetaMetro registry order, `build_options`, `identity_as_built` (MetaMetro's identity of the built graph) and `identity_canonical` (`metametro.bench.canonical_identity`, null when MetaMetro pins none), and `identity_match` (null without a canonical identity); a default `phage_10` build matches, while an explicit Kraken2 output legitimately does not. Every row records `metametro_version` and `metametro_commit` (the installed MetaMetro's git commit, from pip's `direct_url.json` or the editable checkout's `HEAD`; null when unknown). Without `--colouring`, a default-set colouring that MetaMetro did not apply is listed in `colourings_skipped` with `colourings_skipped_reason`, and the run is not ok. With `--colouring`, an unknown name or a selected colouring that cannot run makes that bench an error row. Gold is never a colour. When a bench has no gold, or the gold labels on its graph nodes are bench names such as `taxon_1` rather than NCBI taxon ids (a stale entry in `taxon_values.tsv` does not count), any gold taxon id is missing from the TAXDUMP, or MetaMetro refuses the gold digest (`gold digest check failed: ...`), `metrics` is null and `metrics_reason` says why, and `solved` is false; `metrics.json` is written for every built bench, solved or not, with `resolver`, `metrics`, and `metrics_reason`; this is the case for every current in-process bench. `phage_10` is the five-phage bench at 10× read depth (`phage_species_5_x10`). MetaMetro pins its five genomes; `metametro benchfetch phage_10` downloads them into the MetaMetro checkout. The assembly runs with `--execute`, or when MetaMetro's own checks find the pinned genomes, samovar, and MEGAHIT. Otherwise the command records the MetaMetro contract for that bench, and `missing` lists the errors MetaMetro raised, including the `metametro benchfetch` command for missing genomes. A requested bench that ends as a contract or an error, or is built with a requested colouring missing (`colourings_skipped`), makes the run not ok (exit 1); skipped or solved benches beside it do not change that. A contract row carries `taxdump` and `taxdump_source`, both null when no TAXDUMP was resolved.

With no command, the CLI runs a three-node toy and prints JSON. `bench` reads Kraken2 output already stored for `samovar10`, builds the 4-mer graph, colours nodes and edges, and writes each hypothesis under `benchmark/{hypothesis}/{dataset}/`. It aligns the `samovar10/reads` FASTQ files to the assembly with minimap2 and writes `assigned_reads` and `unclassified_reads` from those alignments. The abundance itself stays length-weighted. Reusable counts and edges go to `./intermediate`. `samovar10_ont1b` repeats the same FASTA, Kraken2 output, and ground truth, so it is not a second dataset. On `samovar10`, `genome_abundance` matches the base share, so the benchmark scores how bases are classified.

## Examples

Genomes, reads, and indexes are not committed. Each directory's README is the protocol. Scores are in that directory's `RESULTS.md`, at the rank the design can still match.

| Example | Score rank | Reported methods | Design |
|---------|------------|------------------|--------|
| `examples/toy` | — | `gated_neighbour` vs `initial_colouring` | Three nodes. Neighbour mixing must beat the hard colouring on L1. |
| `samovar10`, `examples/heldout_genera`, `examples/half_strains` | species | 17 assembly hypotheses (+ Kraken2/Kaiju read baselines in examples) | The simulated species is in the reference. |
| `examples/low75`, `examples/low75half` | genus | 17 assembly hypotheses + Kraken2/Kaiju read baselines | The database species is a different species of the same genus. |
| `examples/low75_enriched`, `examples/low75half_enriched` | genus | Read-level Kraken2/Kaiju + `k141`/`k21` FASTG neighbour-fill & 4-mer graph (`ds/score.py`) | Same genera at 10× read depth. |
| `examples/high100`, `examples/half100half` | family | 17 assembly hypotheses + Kraken2/Kaiju read baselines | Communities are paired inside a family, including pairs from different genera. |
| `examples/high100_enriched`, `examples/half100half_enriched` | family | Read-level Kraken2/Kaiju + `k141`/`k21` FASTG neighbour-fill & 4-mer graph (`ds/score.py`) | Same families at 10× read depth. |

`examples/heldout_genera/` builds twenty simulated assemblies and uses twenty held-out assemblies as the Kraken2 and Kaiju databases. `examples/half_strains/` repeats that pipeline on every other strain. `examples/low75/` uses 25 genera each of bacteria, archaea, and viruses. `examples/low75half/` keeps every other of those genera. `examples/high100/` uses 25 families each of bacteria, archaea, viruses, and small eukaryotes, two genomes per family. `examples/half100half/` keeps every other of those families.

## Tests

```bash
pytest -m mandatory    # every commit
pytest                 # mandatory and optional
```

## License

MIT. See [LICENSE](LICENSE).

Cite Kraken 2 for the classifier (Wood, Lu, and Langmead, Genome Biology, 2019, doi:10.1186/s13059-019-1891-0) and [MetaMetro](https://github.com/dsmutin/MetaMetro) for the coloured-graph containers.
