# half100half

Every other family in `examples/high100`, scored at family rank. One hundred families is even, so this keeps 50. Both genomes of a kept family stay: one simulated, one in the Kraken2 and Kaiju databases.

```bash
python examples/half100half/run_example.py
```

Run `examples/high100/run_example.py --stage download` first. The read draw is a new seed-42 lognormal allocation of 100000 paired fragments, not a slice of the 100-family table.

## Output directory

`run_example.py` forwards to MetaMetro (`metametro.bench.legacy.main_for('4domain_family_100_half')`). Outputs are written to MetaMetro's `default_outdir(spec)/work` (`<MetaMetro>/data/bench/<name>/<assembler>/<properties>/work`, or `<outdir>/work` when `--outdir` is passed), not to an in-repo `examples/half100half/work/` directory. Scripts under `ds/` accept `--work <path>` or `METAMALEVICH_EXAMPLE_WORK` pointing to that `work/` directory.
