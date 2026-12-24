# metamalevich features

Current expectation of the implementation. Check a box only after mandatory tests pass and a score exists. A checked row is in this tree. An empty box is specified or tried, and is not a result.

`benchmark/*/samovar10/metrics.yaml` records `software_version: 0.4.1`. The file `VERSION` is newer. Those committed numbers were not regenerated at the current version. Example scores live in each `examples/*/RESULTS.md`. Re-running an example needs the gitignored genomes and the tools named in that example's README.

## Baseline: annotators alone

- [x] Kraken2 and Kaiju on the reads, scored on the example communities against the simulation abundance table
- [x] `initial_colouring`: one-hot of the Kraken contig call, rolled to species
- [x] `probability_sum`: species k-mer fractions, no graph
- [x] `lca`: taxa at or above 5% of the k-mer mass, then their LCA
- [ ] Colourings come from MetaMetro ToCUMG namespaces (`--colouring`); decaying leakage is the MetaMetro update (#325 / CAM1-83). `solve` and `--metametro-bench` read MetaMetro ToCUMG layers (#199), but `bench`/`pipeline` on `samovar10` (`bench.py`) still reads `samovar10/kraken2/whole_contig.output` directly with `cpp/kraken_count`, builds its own `taxon` palette, and ignores `--colouring`; `samovar10` metrics have not been regenerated (the raw `samovar10/` bundle is not present in this checkout).
- [x] `solve --community-work` paints an existing community MEGAHIT FASTG with MetaMetro `kraken2`, `composition_kmeans`, `decaying`, `coverage`, and `entropy`, and scores gold from k-mer membership in the simulated genomes. Rank walks use Samovar; unset `TAXDUMP` or `SAMOVAR_SRC` stops the run.
- [x] `solve` builds a MetaMetro bench with MetaMetro's default colouring set, loads `kraken2`, `composition_kmeans`, and `decaying`, and runs `--resolver` (default `genus_plurality`; `gated_neighbour`, `probability_sum`, `hard`) on the `kraken2` taxa, checked against an NCBI TAXDUMP (#254). It writes per-unitig assignments and a length-weighted profile. A MetaMetro Kraken2 pin counts as Kraken2 input (`phage_10`), and its pinned TAXDUMP is used when none is given; without a given or pinned input a bench is skipped with a reason. Full CI runs it for `bubble_strain_2` and `synthetic_reads_2`, which are skipped because their toy sequences have no Kraken2 pin, and benchbuilds `phage_10` (`phage_species_5_x10`). The job fetches the pinned phage genomes with `metametro benchfetch phage_10`. The job installs MEGAHIT 1.2.9 and SAMOVAR, so `phage_10` is assembled and solved from the MetaMetro Kraken2 and TAXDUMP pins, and the job checks that its row is built and solved with no skipped colouring, `identity_match` true, species hits > 0, and genus >= species; a built bench missing a requested colouring is not ok. The job prints the row on failure too and uploads the solve JSON. Without those programs `phage_10` records its contract and the errors MetaMetro raised, and the run is not ok (#275, #233)
- [ ] `solve` metrics against gold (#280 open, #1173). `metrics` rolls the resolved argmax and the gold taxon ids up the TAXDUMP: primary at species by default (`--rank` selects genus, species, or family), with genus, species, and family all reported, then lineage (gold, a descendant, or an ancestor not above genus; descendant hits counted apart, and ancestor calls above genus counted in `lineage_above_genus` and not as lineage hits), and unresolved calls, each with its denominator; `exact` keeps the exact-taxid scores. Genus and species also carry precision over calls resolved at that rank, recall, and F1. `phage_10` (903 labelled unitigs): genus 718 (recall 79.5%, precision 718/723 = 99.3%, F1 0.883), species 45 (recall 5.0%, precision 45/45, F1 0.095), lineage 870 under the previous rule that counted ancestors up to the root (45 descendants and 152 ancestors above genus; that lineage count was not remeasured after ancestors above genus stopped being lineage hits), unresolved 180 (19.9%), exact 0. Without gold, or with gold names that are not taxon ids, `metrics` is null with a reason. The lineage rule is gold, a descendant, or an ancestor not above genus. The primary solve rank is species by default. The #1173 threshold is still pending. Daniil sets them after this first run. Done under #1194: length-weighted gold profile L1 (`profile_genus.l1` and `exact.l1`), `<workdir>/solve/<bench>/metrics.json` (`metrics_path`), and `solved` is false whenever `metrics` is null (the #1173 threshold on the scores is still open)
- [x] `solve` hardening (#1207): CI MEGAHIT (`environment-ci-tools.yml`, `megahit=1.2.9=haf24da9_8`) and SAMOVAR (`environment-samovar-ci.yml`, exact versions, `nodefaults`) are pinned in env files (F3(b)); MetaMetro `build()` failures and unknown statuses become per-bench error rows, `_PIN_ERRORS` drops `KeyError`/`TypeError`, and explicit-kraken with a broken pin reports the pin error (F4); TAXDUMP provenance records resolved `taxdump_path` and `taxdump_sha256` over `nodes.dmp`/`names.dmp` (F5)
- [x] MetaMetro `0.35.0` compatibility and weighted Kraken2 ToCUMG support (#1368): `external/MetaMetro`, `pyproject.toml`, and `recipe/meta.yaml` pin `metametro==0.35.0`; `tocumg.node_colour_distributions` / `tocumg.edge_colour_distributions` and `solve._colour_distributions` read normalized weights from `cdbg.color_weights` (mapped through `cdbg.mapping`, with uniform fallback when unweighted).
- [x] Reproducible comparison against raw Kraken 2 baseline on synthetic MetaMetro benches (#1369): `compare.compare_bench_against_kraken2` / `compare.compare_synthetic_bench`, mandatory tests in `tests/test_compare.py`, and summary tables in `docs/kraken2-baseline-comparison.md` and wiki `Benchmark.md`.
- [x] Resolver stability stress tests and multi-member weighted unitig coverage (#1370): `cfa_to_unitig` priority fix in `tocumg.py`, multi-member weight/length/filtering tests in `tests/test_tocumg.py`, edge-case & determinism stress tests in `tests/test_stability.py`, and docs (`docs/stability-coverage.md`, wiki `Testing.md`).

## Colour the graph, then add to that colouring

Node colours are the species k-mer distribution. Edge colours are the renormalized minimum of the two endpoints. MetaMetro stores the mask (`colour_cfa`, then `cfa_to_cdbg`). Posterior weights stay in the hypothesis tables.

- [ ] Bare annotators plus coverage on the node. Coverage is unused in the profile. `examples/half_strains/RESULTS.md` records a coverage-weighted L1 and does not adopt it. There is no coverage colour hypothesis in `bench.HYPOTHESES`.
- [x] Edge colour, and resolvers that read it: `edge_union`, `bayesian_edge`, `gated_neighbour`
- [x] Node k-mer composition graph. `samovar10` rebuilds a canonical 4-mer cosine kNN (`top_k=8`, `min_sim=0.15`). Example communities keep the MEGAHIT FASTG as the assembler edge list; a 4-mer graph computed from those contigs is a second graph.
- [ ] `composition_genus` as a registered bench hypothesis. `src/metamalevich/composition_genus.py` copies a genus label from the nearest labelled contig in canonical 4-mer cosine space (without using the kNN graph), is called only by `examples/*/ds/` scripts, and is not in `bench.HYPOTHESES` or `benchmark/`.
- [x] Decaying signal from neighbouring nodes: `leakage` (decay 0.5, 4 iterations)
- [x] Line-graph flip (nodes and edges swap): `flip.py`, then `leakage_flipped`, `label_drop_flipped`, `logistic_drop_flipped`
- [x] Logistic filter: `logistic_drop` fits pseudo-labels from neighbour agreement on the same graph. Ground truth is not a feature.
- [x] Further resolvers already scored: `label_drop`, `confident_lock`, `unanimous_rescue`, `cut_then_leak`, `genus_plurality`, `margin_mixture`

## Reprofile

The profile is the length-weighted sum of the resolved distributions. `assigned_reads` comes from read alignments when the bench maps reads.

- [x] Bayesian update on the edge colours: `bayesian_edge`
- [x] Machine learning in the library: logistic label drop only (`label_drop.logistic_label_drop`)
- [ ] GCN, GraphSAGE, and GAT. Plan in `docs/gnn-plan.md` is accepted (#211); implementation not started. The plan splits the work into T1 leakage-free features, T2 held-out baselines, T3 ParaGVAE adapter, and T4 evaluation.
- [x] Path-aware resolver `path_consensus` reads length-2 paths in the local subgraph. Read-to-graph counts are separate: `assigned_reads` and `unclassified_reads` come from minimap2 alignments of the dataset FASTQ files onto the assembly (`read_map.map_reads_minimap2`).

- [x] `--rank deepest` scores each solve call at the deepest rank that call supports. `--rank genus|species|family` stays available.

## Checks that are not met yet

- [x] Abundance scores use the pre-generation origin of each read. The samovar10 `reads/simulation_manifest.tsv` lists one FASTQ per origin genome; `bench.load_truth_abundance` counts those bases and maps `genome_id` through `genome_to_taxonomy.csv`. A manifest with a `taxon_id` column is still read as one row per read. Without a manifest, abundance falls back to `genome_to_taxonomy.csv`. The source and kind are recorded in `metrics.yaml`. Example node F1 still uses minimap2.
- [x] Automated guard against truth/simulated taxon id leakage into trainable model features or graph edges (`leakage_guard.require_no_truth_leakage`, `tests/test_leakage_guard.py`, #267). No GCN is built yet; `examples/low75/ds/colour_features.py` remains an exploratory DS script.
