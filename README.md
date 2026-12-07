# PARTRIDGE

<img src="partridge_logo.png" alt="partridge logo" width="200"/>

[![Documentation](https://readthedocs.org/projects/partridge-iap/badge/?version=latest)](https://partridge-iap.readthedocs.io/en/latest/)
[![GitHub actions status](https://github.com/niekwit/PARTRIDGE/workflows/Tests/badge.svg?branch=main)](https://github.com/niekwit/PARTRIDGE/actions?query=branch%3Amain+workflow%3ATests)

**P**recise **A**nalysis of **R**etro**T**ransposed **R**eplications of **I**APs by **D**eep
**G**enomic **E**nrichment, by Jeremy Deuel <jeremy.deuel@usz.ch>.

PARTRIDGE detects novel insertions of IAP (intracisternal A-particle) retrotransposons in
hybridisation-capture enriched, paired-end sequencing data. It finds reads that span the junction
between the genome and the LTR of an IAP copy absent from the reference genome, groups them into
insertion sites, separates sites found in one animal (candidate somatic insertions) from sites
shared between animals (inherited), and checks each candidate against a set of validation rules.

**Documentation: <https://partridge-iap.readthedocs.io>**

## Quick start

### Snakemake workflow (recommended)

From FASTQ files to flagged insertion sites, QC reports and plots. You need Snakemake 8.25.5 or
later and conda.

```bash
git clone https://github.com/niekwit/PARTRIDGE.git /path/to/PARTRIDGE

mkdir -p my_analysis/reads          # {sample}_R1_001.fastq.gz, {sample}_R2_001.fastq.gz
cp -r /path/to/PARTRIDGE/snakemake/config my_analysis/
# edit my_analysis/config/metadata.xlsx (Expt.ID, mouse, genotype) and config.yaml

cd my_analysis
snakemake --snakefile /path/to/PARTRIDGE/snakemake/workflow/Snakefile --cores 24 --sdm conda
```

See [`snakemake/README.md`](snakemake/README.md) and the
[workflow documentation](https://partridge-iap.readthedocs.io/en/latest/workflow/overview.html).

### Standalone scripts

```bash
conda env create -f environment.yaml
conda activate partridge
hmmpress resources/iap.hmm

# step 2 on the test data: reads with evidence of an IAP insertion
python partridge/isa_hmmer2.py --bam test_data/test.bam --outdir test_data --threads 1
```

Continue with the [tutorial](https://partridge-iap.readthedocs.io/en/latest/tutorial.html), which
runs all steps on `test_data/`.

## Documentation

| Topic | Page |
|---|---|
| Installation | [installation](https://partridge-iap.readthedocs.io/en/latest/installation.html) |
| Tutorial with the test data | [tutorial](https://partridge-iap.readthedocs.io/en/latest/tutorial.html) |
| Wet lab protocol and capture probes | [wet lab](https://partridge-iap.readthedocs.io/en/latest/wetlab.html) |
| Analysis steps 1-6 | [analysis steps](https://partridge-iap.readthedocs.io/en/latest/analysis/steps.html) |
| Validation rules and the automated pre-screen | [validation](https://partridge-iap.readthedocs.io/en/latest/analysis/validation.html) |
| Snakemake workflow: setup, configuration, output | [workflow](https://partridge-iap.readthedocs.io/en/latest/workflow/overview.html) |
| Strain segments (inherited single-animal insertions) | [strain segments](https://partridge-iap.readthedocs.io/en/latest/workflow/strain_segments.html) |
| Options of every script | [command-line reference](https://partridge-iap.readthedocs.io/en/latest/reference/index.html) |

The documentation sources are in [`docs/`](docs/).

## License

PEAR-TREE - paired ends of aberrant retrotransposons in phylogenetic trees

Copyright (C) 2025 Jeremy Deuel <jeremy.deuel@usz.ch>

    This program is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this program.  If not, see <https://www.gnu.org/licenses/>.
