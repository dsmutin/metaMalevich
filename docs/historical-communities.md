# Archived community results

[Original protocols and tables at e46d51e](https://github.com/dsmutin/metaMalevich/tree/e46d51e/examples) remain available for reproduction. Today MetaMetro supplies all ten communities. The four enriched runs (`low75_enriched`, `low75half_enriched`, `high100_enriched`, `half100half_enriched`) used `ds/score.py` for their neighbour and composition scores. Do not mix those with the 17-method historical snapshot.

## Nodes changed on `samovar10` relative to `probability_sum`

Counts compare `benchmark/<hypothesis>/samovar10/node_assignments.tsv` against `probability_sum` across all 399 contigs (`changed_nodes` counts any change in `taxon_id` or `probability`):

| hypothesis | changed_nodes | changed_argmax | changed_probability |
| --- | ---: | ---: | ---: |
| `bayesian_edge` | 65 | 11 | 65 |
| `confident_lock` | 25 | 7 | 25 |
| `cut_then_leak` | 255 | 9 | 255 |
| `edge_union` | 206 | 9 | 206 |
| `gated_neighbour` | 44 | 22 | 44 |
| `genus_plurality` | 4 | 4 | 0 |
| `initial_colouring` | 62 | 4 | 60 |
| `label_drop` | 9 | 0 | 9 |
| `label_drop_flipped` | 180 | 9 | 180 |
| `lca` | 318 | 318 | 60 |
| `leakage` | 291 | 9 | 291 |
| `leakage_flipped` | 283 | 19 | 283 |
| `logistic_drop` | 0 | 0 | 0 |
| `logistic_drop_flipped` | 206 | 9 | 206 |
| `margin_mixture` | 1 | 0 | 1 |
| `probability_sum` | 0 | 0 | 0 |
| `unanimous_rescue` | 0 | 0 | 0 |

Why `logistic_drop` and `unanimous_rescue` are exact no-ops on `samovar10` (and therefore inherit `probability_sum`'s `beats_initial: true` without moving any node):
- `unanimous_rescue` only modifies nodes with `argmax probability < 0.55` whose outgoing neighbours all share one non-zero argmax taxon in a compatible genus. On `samovar10`, only 4 of 399 contigs fall below `0.55` (`contig_103` `0.5357`, `contig_134` `0.5472`, `contig_146` `0.5276`, `contig_264` `0.5000`), and on the dense `top_k=8` 4-mer kNN graph none of those 4 has unanimous outgoing neighbours in a compatible genus. On sparser MEGAHIT FASTG graphs (`examples/heldout_genera`, `examples/half_strains`) it does rescue nodes.
- `logistic_drop` always preserves each node's argmax (`changed_argmax = 0` by construction) and fits an L2-regularized (`l2=1.0`) logistic filter with an unpenalized bias on graph pseudo-labels. Because almost all 399 `samovar10` contigs are high-confidence positives (`agreement >= 0.5`), class imbalance pushes the bias up so every non-argmax pair still scores `>= 0.5` (`threshold=0.5`) and 0 tails are dropped. On larger, noisier graphs (`examples/heldout_genera`, `examples/half_strains`) it actively drops unsupported tails and lowers L1 (`0.6173` and `0.3795`).
