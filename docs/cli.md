# Command reference

Run `python -m metamalevich` for the toy (`baseline.run_pipeline(None)`). The Python call `run_pipeline(path)` takes the parent of the legacy `samovar10` directory.

## Predict on an existing graph

`metamalevich predict --metametro-bench DIR --colouring kraken2 -o out.json`

Repeat `--colouring` for distinct layers from `kraken2`, `kaiju` and `metax`. All selected layers must exist. Each layer with positive evidence casts one normalized vote per element. Empty votes abstain. A unitig can retain several taxids. No TAXDUMP or gold is needed. Use `--resolver` to choose a rule.

| Rule | Effect |
|---|---|
| `probability_sum` | Keep the pooled distributions. |
| `hard` | Split mass evenly among tied maxima. |
| `gated_neighbour` (default) | Mix uncertain or conflicting calls with outgoing neighbours for three rounds. Empty calls stay empty. |
| `path_consensus` | Vote using agreeing pairs of adjacent endpoints around an uncertain unitig. |
| `bayesian_edge` | Combine input, outgoing neighbours and supplied outgoing link colours. Requires at least one coloured link. |

`-o` / `--output` defaults to stdout. JSON `assignments` maps each unitig to taxid probabilities. An empty object means unresolved. In `profile_fractions`, taxid 0 accounts for unresolved bases. `colourings` gives counts per input layer. Only the Bayesian rule uses link colours. The fractions describe assembled sequence length, with no read reassignment.

## Inspect or benchmark

The following flags belong to the older interface. Without a command, `--metametro-bench` returns graph metadata. Use `--workdir` to keep solve files beyond the process lifetime.

| Command or flag | Default | Meaning |
|-----------------|---------|---------|
| `bench` | | Score `samovar10`. Uses only `samovar10`'s own Kraken palette; `--colouring` does not change it (until CAM1-83) |
| `pipeline` | | Same entry as `bench`. Uses only `samovar10`'s own Kraken palette; `--colouring` does not change it (until CAM1-83) |
| `solve` | | Build MetaMetro benches and resolve their colours. Supply `--bench` or `--community-work`. Named benches use the first Kraken2 or Metax layer. Community work requires Kraken2. |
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
| `--metax-db` | unset | Metax database (`.mxi` or `metax_db.json`), passed to MetaMetro `build()` |
| `--metax-dmp-dir` | unset | NCBI taxdump directory for Metax, passed to MetaMetro `build()` |
| `--metax-output` | unset | Metax classification file (`.classify.txt.gz` or `.classify.txt`), passed to MetaMetro `build()` |
| `--resolver` | `genus_plurality` | `genus_plurality`, `gated_neighbour`, `probability_sum`, `hard`, or `path_consensus` |
| `--rank` | `species` | Primary solve gold rank: `genus`, `species`, `family`, or `deepest`. `deepest` scores each call at the deepest rank that call supports. |
| `--taxdump` | `$TAXDUMP` | NCBI TAXDUMP directory with `nodes.dmp` and `names.dmp` |
| `--community-work` | unset | Existing community `work/` directory. `solve` colours its MEGAHIT FASTG with MetaMetro and scores origin-genome gold |
| `--accessions` | `accessions.tsv` beside `--community-work` | Accession pin that maps each simulated genome to its taxid |
