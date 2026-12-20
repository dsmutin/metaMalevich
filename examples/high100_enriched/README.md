# high100_enriched

The high100 families at ten times the read depth. The accession table is the high100 pin. The read budget is 1000000 paired fragments, seed 42. Score at family.

Tools are pinned in `environment-examples.yml`.

```bash
python examples/high100_enriched/run_example.py
```

## Output directory

`run_example.py` forwards to MetaMetro (`metametro.bench.legacy.main_for('4domain_family_100_x10')`). Outputs are written to MetaMetro's `default_outdir(spec)/work` (`<MetaMetro>/data/bench/<name>/<assembler>/<properties>/work`, or `<outdir>/work` when MetaMetro is invoked directly with `--outdir`; `run_example.py` forwards `--stage`), not to an in-repo `examples/high100_enriched/work/` directory. Scripts under `ds/` accept `--work <path>` or `METAMALEVICH_EXAMPLE_WORK` pointing to that `work/` directory.
