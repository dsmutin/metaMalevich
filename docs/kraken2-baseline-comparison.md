# MetaMalevich vs Raw Kraken 2 Baseline on Synthetic MetaMetro Benches (#1369)

Reproducible comparison of metaMalevich graph resolvers against the **raw Kraken 2 baseline** (column 3 classified `taxid` from `nodes.kraken`, scored directly on bench unitigs with `solve._gold_metrics`) on MetaMetro synthetic benches (`phage_10`, `bubble_strain_2`, `synthetic_reads_2`), with no external Kraken 2 database required in CI.

## How to reproduce

- **In-process synthetic benches (`bubble_strain_2`, `synthetic_reads_2`, no external DB in CI):**
  `pytest -m mandatory tests/test_compare.py` runs `metamalevich.compare.compare_synthetic_bench` and `compare_bench_against_kraken2` with a fixed Kraken 2 output file and minimal TAXDUMP.
  - Note on gold labels: out of the box, `bubble_strain_2` and `synthetic_reads_2` carry non-NCBI bench names (`taxon_1`, `taxon_2`), so `solved` is `False` and NCBI metrics are `null` unless numeric NCBI taxids are provided (as `test_compare_bench_with_ncbi_gold_verifies_raw_baseline_metrics_and_signed_deltas` does).
- **Canonical `phage_10` (`phage_species_5_x10`, 903 labelled unitigs, unweighted `kraken2` hit-list layer):**
  ```python
  from pathlib import Path
  from metamalevich.compare import compare_bench_against_kraken2, format_markdown_table
  from metamalevich.solve import _pinned_taxdump_dir
  from metamalevich.taxonomy import parse_taxdump

  taxonomy = parse_taxdump(_pinned_taxdump_dir("phage_10"))
  kraken = Path("external/MetaMetro/src/metametro/bench/data/pins/phage_species_5_x10/kraken2/nodes.kraken")
  report = compare_bench_against_kraken2(
      Path("/workspace/tests_outs/mmal-stability-2026-12-24/p10canon"),
      taxonomy,
      kraken_output=kraken,
      workdir=Path("/tmp/mmal-1369-p10"),
      colouring_sets=(("kraken2",), ("kraken2", "composition_kmeans", "decaying")),
  )
  print(format_markdown_table(report))
  ```

## Canonical `phage_10` results (903 labelled unitigs)

| Colourings | Resolver | Species hits | Species F1 | Genus hits | Genus F1 | Δ Genus F1 | Family hits | Deepest recall | Unresolved | Genus L1 | Δ Genus L1 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `raw_kraken2` | `raw_kraken2` | 475 | 0.686 | 779 | 0.925 | — | 867 | 0.951 | 121 | 0.066 | — |
| `kraken2` | `hard` | 113 | 0.222 | 718 | 0.883 | -0.041 | 863 | 0.949 | 180 | 0.753 | +0.687 |
| `kraken2` | `probability_sum` | 113 | 0.222 | 718 | 0.883 | -0.041 | 863 | 0.949 | 180 | 0.753 | +0.687 |
| `kraken2` | `genus_plurality` | 45 | 0.095 | 718 | 0.883 | -0.041 | 863 | 0.950 | 180 | 0.192 | +0.127 |
| `kraken2` | `gated_neighbour` | 54 | 0.113 | 642 | 0.825 | -0.100 | 858 | 0.939 | 249 | 0.729 | +0.663 |
| `kraken2` | `path_consensus` | 99 | 0.197 | 707 | 0.875 | -0.050 | 880 | 0.967 | 190 | 0.673 | +0.607 |
| `kraken2+composition_kmeans+decaying` | `hard` | 113 | 0.222 | 718 | 0.883 | -0.041 | 863 | 0.949 | 180 | 0.753 | +0.687 |
| `kraken2+composition_kmeans+decaying` | `probability_sum` | 113 | 0.222 | 718 | 0.883 | -0.041 | 863 | 0.949 | 180 | 0.753 | +0.687 |
| `kraken2+composition_kmeans+decaying` | `genus_plurality` | 45 | 0.095 | 718 | 0.883 | -0.041 | 863 | 0.950 | 180 | 0.192 | +0.127 |
| `kraken2+composition_kmeans+decaying` | `gated_neighbour` | 54 | 0.113 | 642 | 0.825 | -0.100 | 858 | 0.939 | 249 | 0.729 | +0.663 |
| `kraken2+composition_kmeans+decaying` | `path_consensus` | 99 | 0.197 | 707 | 0.875 | -0.050 | 880 | 0.967 | 190 | 0.673 | +0.607 |

Non-taxonomic colouring-set check across 2 set(s): invariant (`max_profile_l1_diff = 0.000000`; `solve` currently reads only the `kraken2` namespace).

## Takeaways

- **Why unweighted `hard` diverges from `raw_kraken2`:** the canonical `phage_10` bench stores an unweighted `kraken2` hit-list layer (`color_weights` absent). `tocumg.node_colour_distributions` assigns uniform mass across all hit-list taxids on a unitig, so `hard` breaks ties by lowest taxid on 659/983 unitigs and disagrees with raw Kraken 2 column 3 on 427/983 unitigs.
- **Raw Kraken 2 vs current unweighted resolvers:** raw Kraken 2 column 3 leads on species hits (`475`, F1 `0.686`), genus F1 (`0.925`), unresolved count (`121`), and genus profile L1 (`0.066`). Among unweighted resolvers, `genus_plurality` recovers most of the profiling gap relative to unweighted `hard` (`0.753 -> 0.192`), but still trails raw Kraken 2 (`+0.127` L1). Rebuilding benches with MetaMetro `0.35.0` weighted Kraken 2 (`#1368`) is needed before graph resolvers start from the same per-taxon evidence as raw Kraken 2.
- **Where graph resolution already beats raw Kraken 2:** `path_consensus` improves family hits (`867 -> 880`, `+13`) and deepest recall (`0.951 -> 0.967`, `+0.016`) even on the unweighted layer.
- **Non-taxonomic colouring-set invariance (by construction):** `solve._resolve_built` reads only the `kraken2` namespace (`solve.py:456`) and ignores `composition_kmeans` and `decaying`, so `max_profile_l1_diff = 0.0` confirms that loading additional non-taxonomic layers does not perturb taxonomic resolution; it is not an empirical test of stability across different taxonomic colourings.

## Read-level Kraken 2 baseline and library metadata (`#1372`)

- `compare_bench_against_kraken2` propagates declared sequencing libraries from `manifest.yaml` into `report["libraries"]` via `metametro.bench.bench_libraries` (`MetaMetro 0.37.0+`, `#1361`).
- Profiling metrics (`l1`, `bray_curtis`, `pearson`, `spearman`, `r2`, `presence_f1`, `presence_precision`, `presence_recall`, `jaccard`) are delegated to `metametro.bench.scoring.abundance_scores` (`MetaMetro 0.38.0`, `#1363`, `#1375`), with `genus_profile_jaccard` and `exact_profile_jaccard` included in comparison rows and `Genus Jaccard` rendered in `format_markdown_table`.
- Realized profiling truth (`MetaMetro 0.39.0`, `#1364`, `#1377`): when read metadata (`work/metadata.tsv` → `reads/metadata.tsv` → `ground_truth/read_to_genome.tsv` → `reads/ground_truth/read_to_genome.tsv`) and numeric `genome_to_taxid` are present, `realized_truth_for_bench` builds a `ProfilingTruth(source="realized")` via `metametro.bench.scoring.realized_truth_from_read_metadata`, and `compare_bench_against_kraken2` attaches `report["truth_sources"]["realized"]` plus `row["realized_profile_scores"]` (`truth_source="realized"`).
- When a per-read Kraken 2 output (`read_kraken_output`, or auto-discovered in order `reads/kraken2.output`, `kraken2/reads.kraken`) and read-to-genome truth (`read_to_genome`, or auto-discovered in order `ground_truth/read_to_genome.tsv`, `reads/ground_truth/read_to_genome.tsv`, `reads/metadata.tsv`) plus numeric `genome_to_taxid` metadata (`ground_truth/taxon_values.tsv`, `ground_truth/metadata.tsv`, `metadata.tsv`) are present, `score_read_level_kraken2` evaluates the read-level Kraken 2 baseline at `species` and `genus` (configurable via `read_binning_ranks`) using `metametro.bench.scoring.read_binning` (`#1362`) and stores it in `report["read_binning_baseline"]`.
