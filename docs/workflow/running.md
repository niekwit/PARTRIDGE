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
