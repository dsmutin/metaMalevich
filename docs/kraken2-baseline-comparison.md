# MetaMalevich vs Raw Kraken 2 Baseline on Synthetic MetaMetro Benches (#1369)

Reproducible comparison of metaMalevich graph resolvers against the raw Kraken 2 hard-call baseline (`hard`) on MetaMetro synthetic benches (`phage_10`, `bubble_strain_2`, `synthetic_reads_2`), with no external Kraken 2 database required in CI.

## How to reproduce

- **In-process synthetic benches (`bubble_strain_2`, `synthetic_reads_2`, no external DB):**
  `metamalevich.compare.compare_synthetic_bench(...)` builds the MetaMetro bench with a fixed Kraken 2 output file and minimal TAXDUMP, runs `hard` alongside `probability_sum`, `genus_plurality`, `gated_neighbour`, and `path_consensus`, computes deltas vs `hard`, and checks stability across colouring sets (`tests/test_compare.py`).
- **Canonical `phage_10` (`phage_species_5_x10`, 903 labelled unitigs, MetaMetro `0.35.0` pinned TAXDUMP):**
  `metamalevich.compare.compare_bench_against_kraken2(phage10_dir, taxonomy, workdir=..., colouring_sets=(("kraken2",), ("kraken2", "composition_kmeans", "decaying")))`.

## Canonical `phage_10` results (903 labelled unitigs)

| Colourings | Resolver | Species hits | Species F1 | Genus hits | Genus F1 | Δ Genus F1 | Family hits | Deepest recall | Unresolved | Genus L1 | Δ Genus L1 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `kraken2` | `hard` | 113 | 0.222 | 718 | 0.883 | — | 863 | 0.949 | 180 | 0.753 | — |
| `kraken2` | `probability_sum` | 113 | 0.222 | 718 | 0.883 | +0.000 | 863 | 0.949 | 180 | 0.753 | +0.000 |
| `kraken2` | `genus_plurality` | 45 | 0.095 | 718 | 0.883 | +0.000 | 863 | 0.950 | 180 | 0.192 | -0.560 |
| `kraken2` | `gated_neighbour` | 54 | 0.113 | 642 | 0.825 | -0.058 | 858 | 0.939 | 249 | 0.729 | -0.023 |
| `kraken2` | `path_consensus` | 99 | 0.197 | 707 | 0.875 | -0.008 | 880 | 0.967 | 190 | 0.673 | -0.080 |
| `kraken2+composition_kmeans+decaying` | `hard` | 113 | 0.222 | 718 | 0.883 | — | 863 | 0.949 | 180 | 0.753 | — |
| `kraken2+composition_kmeans+decaying` | `probability_sum` | 113 | 0.222 | 718 | 0.883 | +0.000 | 863 | 0.949 | 180 | 0.753 | +0.000 |
| `kraken2+composition_kmeans+decaying` | `genus_plurality` | 45 | 0.095 | 718 | 0.883 | +0.000 | 863 | 0.950 | 180 | 0.192 | -0.560 |
| `kraken2+composition_kmeans+decaying` | `gated_neighbour` | 54 | 0.113 | 642 | 0.825 | -0.058 | 858 | 0.939 | 249 | 0.729 | -0.023 |
| `kraken2+composition_kmeans+decaying` | `path_consensus` | 99 | 0.197 | 707 | 0.875 | -0.008 | 880 | 0.967 | 190 | 0.673 | -0.080 |

Colouring-set stability across 2 sets (`kraken2` vs `kraken2+composition_kmeans+decaying`): **stable** (max profile L1 diff `0.000000` for all 5 resolvers).

## Takeaway

- **Genus abundance profiling (`genus_plurality`):** cuts genus profile L1 from `0.753` to `0.192` (`-0.560` vs raw Kraken 2 `hard`) while preserving genus hits (`718/903`, genus F1 `0.883`), at the cost of rolling ambiguous species calls up to genus (species hits `113 -> 45`).
- **Coarser / deepest recall (`path_consensus`):** raises family hits (`863 -> 880`) and deepest recall (`0.949 -> 0.967`) and lowers genus L1 (`0.753 -> 0.673`, `-0.080`), with a small drop in species hits (`113 -> 99`).
- **Over-smoothing (`gated_neighbour`):** worsens classification on `phage_10` (genus F1 `-0.058`, unresolved `180 -> 249`) despite a slight genus L1 drop (`-0.023`).
- **Colouring-set stability:** adding non-taxonomic MetaMetro layers (`composition_kmeans`, `decaying`) beside `kraken2` does not perturb any resolver's taxonomic profile (`max_profile_l1_diff = 0.0`).
