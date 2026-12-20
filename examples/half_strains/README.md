# Half of the held-out strains

Same simulation, databases, assembly, and reprofiling as `examples/heldout_genera`, on ten of the twenty downloaded strains. Genomes are not downloaded again and are not committed. Reads, indexes, and the assembly are written by MetaMetro under its bench output directory (`default_outdir(spec)/work`, or `<outdir>/work` when MetaMetro is run with `--outdir`).

## Which strains

`accessions.tsv` is every other pair in the order pairs first appear in `examples/heldout_genera/accessions.tsv`. That is ten strains and twenty assemblies. Each kept pair still puts one assembly in the metagenome and the other in the database.

| pair_id | genus |
|---------|-------|
| eco_albertii | Escherichia |
| eco_marmotae | Escherichia |
| eco_coli | Escherichia |
| shi_sonnei | Shigella |
| shi_dysenteriae | Shigella |
| pse_aeruginosa | Pseudomonas |
| pse_fluorescens | Pseudomonas |
| pse_protegens | Pseudomonas |
| str_pyogenes | Streptococcus |
| str_mutans | Streptococcus |

Escherichia and Pseudomonas contribute three pairs each. Shigella and Streptococcus contribute two. The other ten strains stay in the full example only.

## Run

Use the same programs and versions as the full example (`environment-examples.yml`, Samovar `d6bb8246f9e31c7890f4393aa92bc7e0aa53d593`). From the repository root, after `examples/heldout_genera/run_example.py --stage download`:

```bash
python examples/half_strains/run_example.py
```

Read allocation is again `random.Random(42).lognormvariate(0, 1.5)` and 100000 paired fragments. The draw is for these ten genomes, not a slice of the twenty-genome abundance table. Kraken2, Kaiju (`fetch_missing=False` on the pinned database FASTA), MEGAHIT `meta-sensitive`, the k141 FASTG, and the current resolvers are unchanged. Measured scores are in `RESULTS.md`.

## Output directory

`run_example.py` forwards to MetaMetro (`metametro.bench.legacy.main_for('bacteria_strain_10')`). Outputs are written to MetaMetro's `default_outdir(spec)/work` (`<MetaMetro>/data/bench/<name>/<assembler>/<properties>/work`, or `<outdir>/work` when MetaMetro is invoked directly with `--outdir`; `run_example.py` forwards `--stage`), not to an in-repo `examples/half_strains/work/` directory. Scripts under `ds/` accept `--work <path>` or `METAMALEVICH_EXAMPLE_WORK` pointing to that `work/` directory.
