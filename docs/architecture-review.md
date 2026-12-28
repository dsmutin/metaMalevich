# Architecture review of e46d51e

Scope: CLI, graph ownership, prediction, score support, examples and CI. The baseline is the requested separation of prepared observations, inference and independent evaluation, plus repository rules. No method-decision.md was present. This is a source review with regression tests. Historical benchmark scores were not regenerated.

| Priority | Evidence at review | Impact and disposition |
|---|---|---|
| High | `bench.py:590–617` replaced FASTA lengths with the truth CSV before `decision_variants`. | Gold metadata could change predictions and normalization. No evidence that a taxid itself was passed. Fixed by checking sequence lengths and loading labels after inference. The regression fixture changes a gold length to 99999. |
| High | `bench.py:_write_hypothesis` recorded genus in the manifest but `compare_to_initial` keyed only on dataset. The abundance chart also looked up genus IDs in a species table. | A genus score could win against a species baseline. Fixed by carrying rank, returning null with a reason when the baseline is absent and restricting species plots to species estimates. |
| High | `bench.py:564–574,621–650`, `native.py`, `bridge.py`, `flip.py`, `composition_genus.py` and `community_solve.py` still prepare graph inputs or transformations locally. | New inference bypasses these paths. Port the remaining builders and origin projection to upstream contracts before removing compatibility commands. A repeatable old benchmark still depends on the legacy route. |
| High | `solve.py:133,485–524` chooses the first taxonomic source and assigns unit link weights. The previous inspection mode returned metadata only. | Added independent `predict` with explicit multi-source pooling and optional Bayesian link evidence. Legacy solve keeps its original semantics. Test fusion, missing layers and prediction with the gold directory removed. |
| Medium | `solve.py` derives `solved` from available metrics. | An unscorable run can write valid predictions. Use `predict` for inference. Split prediction and scoring statuses in a future solve revision. |
| Medium | Ten example accession tables duplicated upstream. | Compared normalized text against all ten MetaMetro 0.42.1 pins. All matched. Retired their local runners and tests specific to those runners. CI checks the upstream aliases, ranks, read budgets and pairs. Historical protocols remain [in Git](historical-communities.md). |
| Medium | The release pin lagged MetaMetro by a patch. | Updated the gitlink, recipe and project constraint. Keep required CI reproducible and run a separate compatibility check against the latest stable tag. |

## Validation limits

The equal-vote pool is an explicit baseline. Link annotations can come from the same classifiers as node annotations, so Bayesian weights need calibration. An allowlist cannot detect gold disguised as a valid classifier layer. Audit provenance upstream. The legacy 17-method snapshot uses an older implementation and a composition graph. It provides no evidence of improvement by the new predictor. A new accuracy study must separate development and evaluation communities.
