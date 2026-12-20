# Held-out genera

One simulated metagenome from twenty assemblies. The other twenty assemblies, one different genome from each pair, are the only sequences in the Kraken2 and Kaiju databases. Nothing under `data/` or the MetaMetro output `work/` directory is committed.

## What is pinned

`accessions.tsv` lists 40 NCBI Assembly accessions: five pairs in each of Escherichia, Shigella, Pseudomonas, and Streptococcus. Four Escherichia pairs are not E. coli. A pair is two assemblies of the same species with different sequence lengths. Where NCBI had a RefSeq reference, that assembly is the database genome and the other strain is simulated. `Pseudomonas stutzeri` is not included: the NCBI summary for that taxid returned `Stutzerimonas stutzeri`.

The read allocation is `random.Random.lognormvariate(0, 1.5)` with seed 42, then rounded so the 20 genomes sum to 100000 and none is zero. `100000` is the Samovar `--total_reads` value: paired fragments, not fold coverage. Across these genome sizes that sample is well below 1× for most genomes.

## Run

Install the package environment (`environment.yml`) and the example tools (`environment-examples.yml`). Run the example with the package environment's Python and the example-tool `bin` directory on `PATH`. Activating only `metamalevich-examples` does not install `metamalevich` or MetaMetro.

Samovar is not in either conda file. Check out `https://github.com/ctlab/samovar.git` at commit `d6bb8246f9e31c7890f4393aa92bc7e0aa53d593`, create its runtime with `conda env create -n samovar -f environment-samovar-ci.yml`, activate that environment, run `./install.sh` in the checkout, and put the checkout `bin` directory on `PATH`. Set `SAMOVAR_SRC` to the same checkout. The example tools are:

| Program | Version used while preparing this example |
|---------|-----------------------------------------------|
| NCBI datasets | 18.36.0 |
| MEGAHIT | 1.2.9 (bioconda build `haf24da9_8`) |
| minimap2 | 2.31 (bioconda build `h118bc1c_0`), used only for contig-to-genome truth |
| Kraken2 | 2.0.7-beta |
| Kaiju | 1.10.1 |
| InSilicoSeq `iss` | 2.0.1 |
| snakemake | 9.12.0 |

Create the tool environment with `conda env create -f environment-examples.yml`.

From the repository root, with the package environment active and the example-tool `bin` directory plus the Samovar `bin` directory on `PATH`:

```bash
conda activate metamalevich
export PATH="/path/to/metamalevich-examples/bin:/path/to/samovar/bin:$PATH"
"$CONDA_PREFIX/bin/python" examples/heldout_genera/run_example.py
```

Stages resume. `--stage download` only fetches and validates assemblies. Samovar `generate` writes the InSilicoSeq pipeline; the MetaMetro generator then runs `<outdir>/work/iss/.generate/generate.sh`. Samovar `build --type kraken2 --no-example-omit` indexes the database half. Its snakemake preprocess is given `mutation_rate: 0`; the Kraken2 index is built from the unmodified FASTA directory. `samovar build --type kaiju` downloads the latest RefSeq proteome for each taxid, which is not the pinned assembly, so Kaiju is built with Samovar's `add_database_kaiju(..., fetch_missing=False)` on those FASTA files (6-frame translation only).

Measured scores and the error breakdown are in `RESULTS.md`. MEGAHIT uses the documented `--presets meta-sensitive` and `--keep-tmp-files`. The assembly graph is `megahit_toolkit contig2fastg` on the highest `k<int>.contigs.fa` (not `k<int>.final.contigs.fa`, which the toolkit writes as an empty FASTG). Reverse-complement FASTG records are dropped. The example does not replace a missing assembly graph with a 4-mer kNN. When MetaMetro imports, the same graph is written as a coloured CFA and CDBG under `<outdir>/work/reprofile/tocumg/`. The CFA metadata field `graph_type` is the library's fixed label; the example records the graph as `megahit_fastg`.

## Scores

`<outdir>/work/metrics.tsv` (in MetaMetro's output directory) compares Kraken2, Kaiju, and the current metaMalevich hypotheses to the simulated species read fractions. `r2` is the square of the Pearson correlation of those fractions. `presence_f1` is the set F1 of species with a non-zero fraction. Node F1 is filled when `minimap2` is on `PATH` (`-x asm20` when that preset is in the help text).

`plot_errors.py` writes Altair charts to `figures/`. The samovar10 charts use the committed benchmark table and do not need this download.

## Output directory

`run_example.py` forwards to MetaMetro (`metametro.bench.legacy.main_for('bacteria_species_20_heldout')`). Outputs are written to MetaMetro's `default_outdir(spec)/work` (`<MetaMetro>/data/bench/<name>/<assembler>/<properties>/work`, or `<outdir>/work` when MetaMetro is invoked directly with `--outdir`; `run_example.py` forwards `--stage`), not to an in-repo `examples/heldout_genera/work/` directory. Scripts under `ds/` accept `--work <path>` or `METAMALEVICH_EXAMPLE_WORK` pointing to that `work/` directory.
