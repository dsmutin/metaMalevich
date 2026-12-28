# What MetaMalevich estimates

Given a fixed metagenomic graph and noisy observations, estimate a distribution of discrete labels for each unitig. The first target is a taxid. A later target can be a MAG ID or a node in a second graph. Predictions remain estimates. An independent reference is required to measure accuracy.

## Ownership

* MetaMetro owns assembly import, topology, graph transformations, mappings, classifier and feature layers, community definitions, pins and gold storage. Graph operations such as building a composition graph, line graph or taxonomic graph belong upstream.
* MetaMalevich reads the prepared layers, updates label weights, and aggregates the estimates. A resolver may suppress, retain or introduce labels from allowed evidence. It leaves the underlying graph unchanged. The only local example is a smoke test.
* The evaluator joins frozen predictions to independent labels. It reports eligible counts, denominators, missingness and the reason for every unavailable score. Changing or removing gold must leave inference unchanged.

## Current contract

`predict` reads a MetaMetro CDBG. It accepts explicit Kraken2, Kaiju and Metax namespaces. For each unitig and each selected source, normalize positive weights or use equal shares over its nonzero taxids when weights are absent. Pool nonempty sources with equal votes. Preserve the full distribution until a hard decision is explicitly requested. Only `bayesian_edge` consumes supplied link palettes. Empty assignments contribute their length to taxid 0.

A profile is the sum of unitig length times predicted probability, divided by total assembly length. A binning result associates an individual sequence with a taxid or MAG. These have different denominators. Read-level claims require a read-to-unitig mapping and a policy for ambiguous and unmapped reads. The current predictor reports unitigs and base fractions.

The legacy `bench` and `solve` paths remain for comparison. Their exceptions are tracked in the [review](docs/architecture-review.md). New models must enter through the prepared-input path.

## What counts as improvement

1. Freeze the reference panel, taxonomy version, origins, eligibility and taxon support before comparison. Separate training, tuning and test communities by underlying genomes. Depth variants and subsets of one community belong to the same split.
2. Compare each classifier alone, pooled unsmoothed probabilities, graph smoothing and each feature ablation on the same samples. Report assigned fraction alongside precision, recall and macro F1 for binning. Profile comparisons include L1, Bray–Curtis, signed Pearson r and squared Pearson r (MetaMetro `r2`). Squaring hides the sign. Track calibration separately. For any future residual R², report its formula and a distinct field.
3. Maximize held-out profile r² at the design rank. Report per-community changes and uncertainty across independent community families. Check error and coverage before recommending a default. A lower L1 with worse F1 is a trade-off.
4. Report species, genus and family separately where identifiable. Exclude unsupported ranks from comparisons with an explicit reason. A missing ancestor or empty support cannot count as a correct match. For constant profiles report an undefined correlation. Distinguish requested composition, realized reads and origin-labelled contigs.

## Development order

1. Complete upstream migration of legacy graph construction and example-specific score preparation. Confirm parity on frozen inputs before retiring each compatibility path. Test pinned releases in CI and probe new MetaMetro tags separately.
2. Add a typed feature interface for GC fraction, coverage, composition and independent node and edge annotations. Keep continuous features separate from classifier probabilities. Track masks, source and units. Test a frozen multi-head rule against the unsmoothed pool with each source withheld.
3. Accept opaque MAG labels and graph-to-read mappings. Preserve unassigned mass and expose assignment uncertainty. Score bins and profiles independently.
4. Use a versioned TAXDUMP projection from MetaMetro. Benchmark LCA backoff for uncertain sets before coupling assembly and taxonomy graphs. Evaluate a two-graph GCN or variational encoder only with leakage checks, held-out families and single-graph controls.
