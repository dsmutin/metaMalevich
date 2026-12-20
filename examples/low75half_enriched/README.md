# low75half_enriched

Every other low75 genus, at 1000000 paired fragments instead of 100000. The accession table is the low75half pin. Score at genus.

Tools are pinned in `environment-examples.yml`.

```bash
python examples/low75half_enriched/run_example.py
```

## Output directory

`run_example.py` forwards to MetaMetro (`metametro.bench.legacy.main_for('3domain_genus_75_half_x10')`). Outputs are written to MetaMetro's `default_outdir(spec)/work` (`<MetaMetro>/data/bench/<name>/<assembler>/<properties>/work`, or `<outdir>/work` when MetaMetro is invoked directly with `--outdir`; `run_example.py` forwards `--stage`), not to an in-repo `examples/low75half_enriched/work/` directory. Scripts under `ds/` accept `--work <path>` or `METAMALEVICH_EXAMPLE_WORK` pointing to that `work/` directory.
