# PARTRIDGE Snakemake workflow

[![Snakemake](https://img.shields.io/badge/snakemake-≥8.25.5-brightgreen.svg)](https://snakemake.github.io)
[![GitHub actions status](https://github.com/niekwit/PARTRIDGE/workflows/Tests/badge.svg?branch=main)](https://github.com/niekwit/PARTRIDGE/actions?query=branch%3Amain+workflow%3ATests)
[![Documentation](https://readthedocs.org/projects/partridge-iap/badge/?version=latest)](https://partridge-iap.readthedocs.io/en/latest/)
[![Docker Hub](https://img.shields.io/badge/docker-niekwit%2Fpartridge--workflow-blue?logo=docker)](https://hub.docker.com/repository/docker/niekwit/partridge-workflow/general)

A Snakemake workflow that detects novel IAP (intracisternal A-particle) retrotransposon insertions
in hybridisation-capture enriched, paired-end sequencing data, based on
[PARTRIDGE](https://github.com/jeremydeuel/PARTRIDGE) by Jeremy Deuel. From FASTQ files it runs:

- read QC, trimming and alignment (`FastQC`, `Trim Galore`, `bwa-mem2`, `MultiQC`) and an ERVK
  capture-enrichment QC;
- extraction of reads with evidence of an IAP insertion (`isa_hmmer2.py`, HMMER) and aggregation
  into insertion sites across samples (`collect_insertions.R`);
- evidence collection and an automated check of the validation rules for every single-animal site
  (`collect_evidence.py`, `flag_novel_insertions.py`);
- detection of chromosome segments from a non-reference strain background, which carry inherited
  IAP insertions that look somatic (`bcftools`, `strain_segments.py`);
- circos, chromosome and SNP-block plots.

**Documentation: <https://partridge-iap.readthedocs.io/en/latest/workflow/overview.html>**

## Quick start

Clone the repository once, and run each analysis in its own directory outside it:

```bash
git clone https://github.com/niekwit/PARTRIDGE.git /path/to/PARTRIDGE

mkdir -p my_analysis/reads
cp -r /path/to/PARTRIDGE/snakemake/config my_analysis/
```

```text
my_analysis/
├── config/
│   ├── config.yaml      # genome, thresholds, plot options
│   └── metadata.xlsx    # Expt.ID, mouse, genotype per sample
└── reads/
    ├── sampleA_R1_001.fastq.gz
    └── sampleA_R2_001.fastq.gz
```

Then, from the analysis directory:

```bash
# dry run
snakemake --snakefile /path/to/PARTRIDGE/snakemake/workflow/Snakefile -n

# with conda
snakemake --snakefile /path/to/PARTRIDGE/snakemake/workflow/Snakefile --cores 24 --sdm conda

# or with apptainer, using the image niekwit/partridge-workflow
snakemake --snakefile /path/to/PARTRIDGE/snakemake/workflow/Snakefile --cores 24 \
  --sdm conda apptainer
```

Keep `snakemake/workflow/` inside the clone: the workflow finds the PARTRIDGE scripts relative to
its Snakefile.

## Documentation

| Topic | Page |
|---|---|
| Steps of the workflow | [overview](https://partridge-iap.readthedocs.io/en/latest/workflow/overview.html) |
| Analysis directory, `metadata.xlsx` and every `config.yaml` key | [setup](https://partridge-iap.readthedocs.io/en/latest/workflow/setup.html) |
| conda, apptainer, profiles | [running](https://partridge-iap.readthedocs.io/en/latest/workflow/running.html) |
| Output files | [output](https://partridge-iap.readthedocs.io/en/latest/workflow/output.html) |
| Strain segments and `cluster_tests.tsv` | [strain segments](https://partridge-iap.readthedocs.io/en/latest/workflow/strain_segments.html) |
| Manual review after the workflow | [review](https://partridge-iap.readthedocs.io/en/latest/workflow/review.html) |
| Tools to cite | [references](https://partridge-iap.readthedocs.io/en/latest/references.html) |

## Authors

- Niek Wit ([@niekwit](https://github.com/niekwit))

PARTRIDGE was developed by Jeremy Deuel ([jeremydeuel/PARTRIDGE](https://github.com/jeremydeuel/PARTRIDGE)).
