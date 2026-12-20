# low75_enriched

The low75 genera at ten times the read depth. The accession table is the low75 pin. The read budget is 1000000 paired fragments, seed 42, the same lognormal draw. Kraken2 and Kaiju indexes are the low75 indexes. Score at genus.

Tools are pinned in `environment-examples.yml`.

```bash
python examples/low75_enriched/run_example.py
```

## Output directory

`run_example.py` forwards to MetaMetro (`metametro.bench.legacy.main_for('3domain_genus_75_x10')`). Outputs are written to MetaMetro's `default_outdir(spec)/work` (`<MetaMetro>/data/bench/<name>/<assembler>/<properties>/work`, or `<outdir>/work` when MetaMetro is invoked directly with `--outdir`; `run_example.py` forwards `--stage`), not to an in-repo `examples/low75_enriched/work/` directory. Scripts under `ds/` accept `--work <path>` or `METAMALEVICH_EXAMPLE_WORK` pointing to that `work/` directory.
