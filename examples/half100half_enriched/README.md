# half100half_enriched

Every other high100 family, at 1000000 paired fragments instead of 100000. The accession table is the half100half pin. Score at family.

Tools are pinned in `environment-examples.yml`.

```bash
python examples/half100half_enriched/run_example.py
```

## Output directory

`run_example.py` forwards to MetaMetro (`metametro.bench.legacy.main_for('4domain_family_100_half_x10')`). Outputs are written to MetaMetro's `default_outdir(spec)/work` (`<MetaMetro>/data/bench/<name>/<assembler>/<properties>/work`, or `<outdir>/work` when MetaMetro is invoked directly with `--outdir`; `run_example.py` forwards `--stage`), not to an in-repo `examples/half100half_enriched/work/` directory. Scripts under `ds/` accept `--work <path>` or `METAMALEVICH_EXAMPLE_WORK` pointing to that `work/` directory.
