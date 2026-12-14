# Run the workflow

Run all commands from the analysis directory and point Snakemake to the Snakefile in the clone.
Check what will be run with a dry run:

```bash
cd my_analysis
snakemake --snakefile /path/to/PARTRIDGE/snakemake/workflow/Snakefile -n
```

## With conda

One conda environment per step, created on the first run:

```bash
snakemake --snakefile /path/to/PARTRIDGE/snakemake/workflow/Snakefile --cores 24 --sdm conda
```

To reuse the environments between analyses, keep them in one place with
`--conda-prefix /path/to/conda_envs`. Keep that directory, and the analysis directory, out of
synchronised folders such as Dropbox: an environment consists of many small files.

## With Apptainer/Singularity

The Docker image
[`niekwit/partridge-workflow`](https://hub.docker.com/repository/docker/niekwit/partridge-workflow/general)
contains the conda environments of all steps:

```bash
snakemake --snakefile /path/to/PARTRIDGE/snakemake/workflow/Snakefile --cores 24 \
  --sdm conda apptainer
```

The image is built from `snakemake/.docker/Dockerfile`
(`snakemake --containerize > Dockerfile`). Rebuild it after adding or changing an environment in
`snakemake/workflow/envs/`.

## Profiles

Memory and thread settings can be set in a
[workflow profile](https://snakemake.readthedocs.io/en/stable/executing/cli.html#profiles) in
`snakemake/profiles/` of the clone and passed with
`--workflow-profile /path/to/PARTRIDGE/snakemake/profiles/<name>`.

## Run time

The strain-segment SNP calling is usually the longest step. It runs one `bcftools` job per
chromosome on all BAMs together, so its run time grows with the number of samples and their
depth; the chromosomes run in parallel when enough `--cores` are given.

A copy of the Snakemake log of each run is saved to
`logs/snakemake/{date}_{time}_snakemake.log`.

## Test run

`snakemake/.test` runs the whole workflow on the original PARTRIDGE test reads
(`test_data/test_raw.r_1/2.fastq.gz`): one sample with one novel insertion, at GRCm39
15:98805467, and its source IAP on chromosome 6. A whole genome cannot be indexed on a CI
runner, so the test aligns to a mini reference of these two regions with flanks
(`test_data/test_reference.fa.gz` and its RepeatMasker table `test_data/test_rmsk.txt.gz`, built
by `test_data/make_test_reference.py`). Contig coordinates start at 1, so the site lies at
`15:10000` and the source at `6:5001-10268`. CI runs it on every pull request and checks that
the site passes all rules and gets a VAF (6 insertion molecules; the source coverage differs from
the whole-genome analysis, so the VAF does too). To run it locally:

```bash
cd snakemake/.test
snakemake -s ../workflow/Snakefile --sdm conda --cores 2
```

With one sample there are no inherited sites and no strain-segment clusters, so those parts run
but stay empty.
