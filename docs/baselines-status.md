# Baseline status (B1–B8, Tier-1, Tier-2)

Status and exclusion rationale for the external baselines listed in the wiki (`Benchmark`, `Contracts`), recorded under `#257` (`CAM1-100`).

| Group | Baseline | Status | Rationale / where covered |
|---|---|---|---|
| B1–B2 | Raw Kraken 2 (`initial_colouring`, column-3 contig & read-level) | **Covered** | `benchmark/initial_colouring/samovar10/metrics.yaml` (legacy `0.4.1`) and reproducible synthetic/phage comparison in `src/metamalevich/compare.py` (`docs/kraken2-baseline-comparison.md`, unitig- and read-level via `metametro.bench.scoring.read_binning`). |
| B3 | Kraken 2 `probability_sum` / `lca` (graph-free) | **Covered** | `benchmark/probability_sum/samovar10/metrics.yaml`, `benchmark/lca/samovar10/metrics.yaml` (legacy `0.4.1`), and `solve --resolver probability_sum`. |
| B4 | Kaiju read/contig classification | **Covered in examples / `solve`** | Supported via `--kaiju-output` / `--kaiju-db` in `solve` and `community_solve`; excluded from `benchmark/*/samovar10` because the gitignored `samovar10/` bundle and Kaiju DB are not in CI. |
| B5 | Metax taxonomic colouring | **Covered in `solve`** | Supported via `--colouring metax` (`--metax-output` / `--metax-db`, MetaMetro `0.41.0+`, `#1382`); excluded from legacy `samovar10` snapshot. |
| B6–B8 | Coverage-weighted & composition-nearest baselines | **Registered in `bench.HYPOTHESES`** | `coverage_weighted` (`#200`) and `composition_genus` (`#206` / `CAM1-90`) are registered in `bench.py` and verified by mandatory tests; legacy `benchmark/*/samovar10` is not regenerated without the gitignored `samovar10/` bundle (`#334`). |
| Tier-1 | Bracken, MetaPhlAn | **Excluded from CI `benchmark/`** | External binaries and reference databases (Bracken k-mer distribution DB, MetaPhlAn marker DB) plus the gitignored `samovar10/` bundle are absent from the repository and CI environment; no fabricated numbers are recorded. |
| Tier-2 | GraphBin2, MetaCoAG, Bifrost, GGCAT | **Excluded from CI `benchmark/`** | External graph-binning / compacted-DBG binaries are not installed in CI and `samovar10/` is absent; graph construction and downstream binning live in MetaMetro (`v0.42.0`) and ParaGVAE respectively. |
