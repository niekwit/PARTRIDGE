# Installation

Clone the repository:

```bash
git clone https://github.com/niekwit/PARTRIDGE.git
cd PARTRIDGE
```

## Snakemake workflow

The workflow only needs Snakemake (8.25.5 or later) and conda. It creates one conda
environment per step, or runs every step in the pre-built container
[`niekwit/partridge-workflow`](https://hub.docker.com/repository/docker/niekwit/partridge-workflow/general).

```bash
conda create -n snakemake -c conda-forge -c bioconda snakemake
conda activate snakemake
```

Continue with [Set up an analysis](workflow/setup.md).

## Standalone scripts

All tools the scripts need are in one conda environment,
[`environment.yaml`](https://github.com/niekwit/PARTRIDGE/blob/main/environment.yaml): Python 3.13
with pysam, pandas and pyhmmer, R 4.5 with the tidyverse, GenomicRanges and Biostrings, HMMER 3.4,
samtools 1.22, bwa-mem2, minimap2, bedtools and BLAT.

```bash
conda env create -f environment.yaml
conda activate partridge
hmmpress resources/iap.hmm
```

`hmmpress` prepares the IAP model for `isa_hmmer2.py`; it only has to be run once.

:::{note}
A conda environment consists of many small files. Create it outside synchronised folders
(Dropbox, OneDrive), for example with `conda env create -p /path/outside/sync/partridge -f
environment.yaml`.
:::

### Without conda

The original installation uses a Python virtual environment and separately installed tools:

- Python 3.13 (3.10 or later is expected to work):

  ```bash
  python -m venv venv
  source venv/bin/activate
  pip install -r env.txt
  ```

- [HMMER 3.4](http://hmmer.org), then `hmmpress resources/iap.hmm`
- [samtools 1.22](https://www.htslib.org)
- [BLAT](https://genome.ucsc.edu/goldenPath/help/blatSpec.html), for the automated validation
  rule 5 (`flag_novel_insertions.py`)
- R 4.5 with:

  ```r
  install.packages(c("ggplot2", "openxlsx", "dplyr", "BiocManager"))
  BiocManager::install(c("GenomicRanges", "Biostrings", "GenomeInfoDb", "BiocGenerics"))
  ```
