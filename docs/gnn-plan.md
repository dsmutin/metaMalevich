# Plan for GCN, GraphSAGE, and GAT resolvers

Status: **Draft plan** (issue `#211` / `CAM1-98`), awaiting owner acceptance before implementation starts. No GNN resolver is implemented in this repository yet.

## 1. Preconditions

`todo.md` and the wiki (`Resolution`, `Pipeline` step 10) require deterministic baselines and leakage controls before adding graph neural networks. Any GNN resolver must satisfy the same contract as `metamalevich.resolve`: it reads node/edge evidence on a fixed graph topology and returns a per-node posterior distribution `dict[str, dict[int, float]]` without modifying the graph or the input evidence maps.

## 2. Data and split protocol

- **Benches:** `samovar10` (399 contigs, 10 genomes, 4-mer cosine kNN), `phage_10` (MetaMetro pinned assembly graph), and MetaMetro community benches (`low75*`, `high100*`, `heldout_genera`, `half_strains` on MEGAHIT FASTG / 4-mer graphs).
- **Splits:** Strictly disjoint by community and held-out taxon (held-out species/genera/families). No genome, contig, or read from a test community may appear in training or hyperparameter selection.
- **Reproducibility:** Pin dataset commit/manifest SHA, random seeds, and MetaMetro version in each run's `metrics.yaml`.

## 3. Leakage control

- **Forbidden inputs:** Simulated per-read `taxon_id` (`reads/simulation_manifest.tsv`), `ground_truth/ground_truth.csv`, `ground_truth/genome_to_taxonomy.csv`, minimap2 truth alignments, and gold profiles must never enter node features, edge weights, or graph colours.
- **Allowed inputs:** Contig Kraken2 k-mer distributions and hard calls, canonical 4-mer composition frequencies, contig length, node coverage (when present), and assembly/kNN graph topology and edge colours exported from MetaMetro ToCUMG.
- **Mandatory contract check:** Feature extraction functions take only graph + annotator inputs (never truth paths), and a mandatory test verifies identical predictions when truth files are absent or perturbed.

## 4. Baselines and reuse of ParaGVAE

- **Internal baselines:** Score every GNN arm against all 17 existing `bench.HYPOTHESES` (`initial_colouring`, `probability_sum`, `lca`, `gated_neighbour`, `bayesian_edge`, `edge_union`, `leakage`, `leakage_flipped`, `label_drop`, `label_drop_flipped`, `logistic_drop`, `logistic_drop_flipped`, `confident_lock`, `unanimous_rescue`, `cut_then_leak`, `genus_plurality`, `margin_mixture`).
- **External baselines:** Compare against Tier-1 annotators (Kraken2, Kaiju; Bracken/MetaPhlAn when available) and Tier-2 graph tools when benchmarked on the same splits.
- **Model reuse:** Reuse the GCN, GraphSAGE, and GAT encoder implementations already built and tested in `ParaGVAE` via a thin adapter instead of duplicating PyTorch Geometric training code inside `metaMalevich`.

## 5. Metrics and promotion gates

- **Node classification:** Macro F1, accuracy, and precision/recall at each bench's target rank (species for `samovar10`/`heldout_genera`/`half_strains`, genus for `phage_10`/`low75*`, family for `high100*`), plus lineage accuracy and unresolved fraction.
- **Abundance reprofiling:** Length-weighted profile L1, Bray-Curtis, Pearson/Spearman, and empirical coverage of the 95% posterior intervals (`reprofile.profile_nodes`).
- **Promotion gate:** A GNN arm is added to `bench.HYPOTHESES` or `solve` only if it achieves `beats_initial: true` (lower L1 and higher macro F1 than `initial_colouring`) and improves over the strongest deterministic baseline (`genus_plurality` / `probability_sum`) on held-out communities while passing all leakage checks.

## 6. Subtasks

1. **T1 — Leakage-free feature contract:** Define the node/edge feature builder from MetaMetro ToCUMG + Kraken2 evidence only, with a mandatory test enforcing zero truth inputs and deterministic output on the toy graph.
2. **T2 — Held-out baseline table:** Record fresh baseline scores for all 17 `bench.HYPOTHESES` on the target held-out community splits (`samovar10`, `phage_10`, `heldout_genera`, `low75*`, `high100*`).
3. **T3 — ParaGVAE GNN adapter (GCN -> GraphSAGE -> GAT):** Implement an optional-dependency adapter mapping MetaMalevich evidence graphs to ParaGVAE's GCN, GraphSAGE, and GAT encoders and returning normalized per-node posterior distributions.
4. **T4 — Evaluation, calibration, and registration:** Benchmark GCN, GraphSAGE, and GAT on the held-out splits against T2 baselines, verify 95% CI calibration, and register passing arms behind an optional extra without breaking the core dependency footprint.
