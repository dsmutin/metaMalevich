# Stability and Multi-Member Weighted Unitig Coverage (#1370)

Summary of mandatory stability and ToCUMG weighted-colouring checks added in `v0.17.0`:

## Multi-member unitig weighting (`tests/test_tocumg.py`)
- **Priority of CFA mapping over `unitig_id` (`tocumg.py`):** `node_colour_distributions` checks `cfa_to_unitig` before falling back to `unitig_id`, preventing weight misrouting when a CFA node id collides with another unitig's id.
- **Length-scaled summation & filtering:** verified on multi-member unitigs that member weights are summed with `mapping.length` scaling, fallback to `unitig.members` (scale `1.0`) works when `mapping` is empty, non-positive / `NaN` / `inf` / non-numeric / other-namespace weights are ignored, and zero-weight taxa are omitted from the output distribution.
- **Edge helper scope:** `edge_colour_distributions` is documented and tested as a standalone helper (uniform fallback on invalid weights); `solve` currently uses unit edge weights (`1.0`).

## Resolver stability & determinism (`tests/test_stability.py`)
All 5 resolvers (`hard`, `probability_sum`, `genus_plurality`, `gated_neighbour`, `path_consensus`) are stress-tested as `mandatory` on:
- Empty graphs (`{}` / `[]`)
- Isolated single-node components (coloured and uncoloured)
- Self-loops and parallel multi-edges
- Unknown taxids absent from NCBI `nodes.dmp` / `names.dmp`
- Strict determinism across 5 repeated runs and invariance to reversed node/edge input order.
