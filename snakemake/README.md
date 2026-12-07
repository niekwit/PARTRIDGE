# PARTRIDGE Snakemake workflow

[![Snakemake](https://img.shields.io/badge/snakemake-≥8.25.5-brightgreen.svg)](https://snakemake.github.io)
[![GitHub actions status](https://github.com/niekwit/PARTRIDGE/workflows/Tests/badge.svg?branch=main)](https://github.com/niekwit/PARTRIDGE/actions?query=branch%3Amain+workflow%3ATests)
[![Documentation](https://readthedocs.org/projects/partridge-iap/badge/?version=latest)](https://partridge-iap.readthedocs.io/en/latest/)
[![Docker Hub](https://img.shields.io/badge/docker-niekwit%2Fpartridge--workflow-blue?logo=docker)](https://hub.docker.com/repository/docker/niekwit/partridge-workflow/general)

A Snakemake workflow that detects novel IAP (intracisternal A-particle) retrotransposon insertions in
hybridisation-capture enriched, paired-end sequencing data. It wraps the bioinformatic steps 1-3 of
[PARTRIDGE](https://github.com/jeremydeuel/PARTRIDGE) (Precise Analysis of retroTransposed
replications of IAPs by deep genomic enrichment) by Jeremy Deuel. Full documentation:
<https://partridge-iap.readthedocs.io>.

- [Workflow overview](#workflow-overview)
- [Usage](#usage)
  - [Set up the analysis directory](#set-up-the-analysis-directory)
  - [Configuration](#configuration)
  - [Run the workflow](#run-the-workflow)
- [Output](#output)
- [After the workflow: manual review](#after-the-workflow-manual-review)
- [Authors](#authors)
- [References](#references)

## Workflow overview

1. Download the reference genome from Ensembl (`wget`)
2. Build the `bwa-mem2` index
3. Quality control of raw reads (`FastQC`)
4. Adapter and quality trimming (`Trim Galore`, Rust version)
5. Alignment to the reference genome and coordinate sorting (`bwa-mem2`, `samtools`)
6. Alignment statistics (`samtools stats`)
7. QC report (`MultiQC`)
8. ERVK enrichment QC: build an ERVK BED file from the UCSC RepeatMasker table and report the
   fraction of reads that are clean, non-clipped hits on known ERVK elements (`ervk_enrichment_qc.py`)
9. Press the IAP HMM (`hmmpress`)
10. Extract chimeric reads with evidence of an IAP insertion per sample (`isa_hmmer2.py`, HMMER)
11. Aggregate insertion sites across all samples, split them into somatic (one mouse) and germline
    (more than one mouse) sites, and write plots and Excel tables (`collect_insertions.R`)
12. Gather the clipped evidence sequences and paired mates of each somatic site per sample, for
    manual review (`collect_evidence.py`)
13. Check every somatic site against the manual validation rules (LTR coverage, repeats, concordant
    LTR start, TSD, source LTR pair with BLAT) and flag possible novel insertions
    (`flag_novel_insertions.py`)
14. Detect chromosome segments from a non-reference strain background: joint SNP calling in all
    samples (`bcftools`), non-reference SNP fractions per sample in 5 Mb bins, and a test of
    whether clusters of single-mouse sites lie on such a segment (`strain_segments.py`)

## Usage

### Set up the analysis directory

Clone the PARTRIDGE repository once; it holds the workflow (`snakemake/workflow/`) and the
PARTRIDGE scripts it calls (`partridge/`, `scripts/`, `resources/iap.hmm`):

```bash
git clone https://github.com/niekwit/PARTRIDGE.git /path/to/PARTRIDGE
```

Run each analysis in its own directory outside the repository. It only needs `config/` and
`reads/`; the workflow and scripts are used from the clone and are not copied in. Start from the
example configuration in the repository:

```bash
mkdir -p my_analysis/reads
cp -r /path/to/PARTRIDGE/snakemake/config my_analysis/
```

The analysis directory must look like this:

```
my_analysis/
├── config/
│   ├── config.yaml
│   └── metadata.xlsx
└── reads/
    ├── sampleA_R1_001.fastq.gz
    ├── sampleA_R2_001.fastq.gz
    ├── sampleB_R1_001.fastq.gz
    └── sampleB_R2_001.fastq.gz
```

- **`reads/`**: paired-end gzipped FASTQ files named `{sample}_R1_001.fastq.gz` and
  `{sample}_R2_001.fastq.gz`, where `{sample}` matches the `Expt.ID` column in `config/metadata.xlsx`.

The workflow finds the PARTRIDGE scripts relative to its own Snakefile, so keep
`snakemake/workflow/` inside the clone: a copy of `workflow/` on its own does not work.

### Configuration

#### `config/metadata.xlsx`

One row per sample, with at least these columns:

| Column    | Description                                                                                          |
| --------- | ---------------------------------------------------------------------------------------------------- |
| `Expt.ID` | Sample name. Must match the FASTQ file prefix in `reads/`.                                           |
| `mouse`   | Mouse (animal) identifier. Insertion sites found in more than one mouse are classified as germline. |
| `genotype` | Genotype of the mouse. Each genotype is one row of `plots/novel_insertions_circos.pdf`; `WT` comes first if present. |

Extra columns (e.g. tissue) are kept and joined to the aggregated insertions table.

Example:

| mouse | Expt.ID | genotype |
| ----- | ------- | -------- |
| M1    | sampleA | WT       |
| M2    | sampleB |

#### `config/config.yaml`

| Key                    | Description                                                                                                         | Default            |
| ---------------------- | ------------------------------------------------------------------------------------------------------------------- | ------------------ |
| `genome`               | Reference genome: `mm39` (GRCm39), `mm38` (GRCm38), `hg38` or `hg19`. PARTRIDGE was developed for `mm39`.         | `mm39`             |
| `ensembl_genome_build` | Ensembl release used to download the genome FASTA.                                                                 | `115`              |
| `trim_galore_args`     | Extra arguments passed to Trim Galore.                                                                              | `--illumina -q 20` |
| `collect_insertions.merge_distance` | Sites in different samples on the same chromosome and strand whose coordinates differ by at most this many bp are merged into one site (`0`: only identical coordinates). | `5` |
| `flag_novel_insertions.extra` | Extra arguments for `flag_novel_insertions.py`, e.g. to change the rule thresholds (`--min-ltr-len`, `--min-tsd`, `--max-tsd`, `--min-identity`). | `""`               |
| `plots` | `circos_include_strain_segment`: draw sites marked `on_strain_segment` in `flagged_insertions.xlsx` (single-mouse sites on a non-reference strain segment, probably inherited) in `novel_insertions_circos.pdf`. | `true` |
| `strain_segments` | SNP calling and filter settings for the strain-segment detection: `min_mapq`, `min_baseq` (reads and bases used for calling), `min_qual` (SNP QUAL), `min_dp` (reads for a genotype to count), `min_called_frac` and `max_nonref_frac` (a SNP is informative when genotyped in at least this fraction of samples and non-reference in at most this fraction, at least one), `bin_size`, `min_sites` (single-mouse sites on one chromosome that make a cluster), `site_flank` (SNPs within this many bp of any insertion site are dropped, so that mismatches at insertion junctions are not counted as SNPs), and `max_cluster_q` and `min_cluster_odds` (a cluster with q at most and odds ratio at least these values marks its sites `on_strain_segment` in `flagged_insertions.xlsx`). | see `config.yaml` |
| `ervk_qc.max_mismatches` | Maximum edit distance (NM tag) for a read to count as fully matching the reference in the ERVK enrichment QC.    | `2`                |
| `ngs_tracker`          | Optional registration of the run with an NGS Tracker server. Set `enabled: false` to skip it.                      | disabled           |

### Run the workflow

Run all commands from the analysis directory and point Snakemake to the Snakefile in the clone.
Check what will be run with a dry run:

```bash
cd my_analysis
snakemake --snakefile /path/to/PARTRIDGE/snakemake/workflow/Snakefile -n
```

Run with **conda** (one environment per rule):

```bash
snakemake --snakefile /path/to/PARTRIDGE/snakemake/workflow/Snakefile --cores 24 --sdm conda
```

Run with **apptainer/singularity**, using the pre-built Docker image
[`niekwit/partridge-workflow`](https://hub.docker.com/repository/docker/niekwit/partridge-workflow/general)
that contains all conda environments of the workflow:

```bash
snakemake --snakefile /path/to/PARTRIDGE/snakemake/workflow/Snakefile --cores 24 --sdm conda apptainer
```

To keep conda environments in a central location (e.g. to reuse them between analyses), add
`--conda-prefix /path/to/conda_envs`.

Memory and thread settings can be set in a [workflow profile](https://snakemake.readthedocs.io/en/stable/executing/cli.html#profiles)
in `profiles/` of the clone (see [`profiles/README.md`](profiles/README.md)) and passed with
`--workflow-profile /path/to/PARTRIDGE/snakemake/profiles/<name>`.

## Output

All results are written to `results/`, downloaded and generated reference files to `resources/`,
and logs to `logs/`.

```
results/
├── fastqc/                       # FastQC reports of the raw reads
├── trimmed/
│   ├── {sample}_R{1,2}.fastq.gz  # trimmed reads
│   └── reports/                  # Trim Galore trimming reports
├── mapped/
│   ├── {sample}.bam              # coordinate-sorted alignments with read group {sample}
│   ├── {sample}.bam.bai          # BAM index
│   └── {sample}.fully_matched.bw # fragment coverage of non-clipped, low-mismatch reads
├── qc/
│   ├── samtools_stats/{sample}.txt
│   ├── ervk_enrichment_qc.csv    # % of all reads that are clean hits on known ERVK elements
│   ├── ervk_enrichment_qc.pdf    # bar chart of the same percentage per sample
│   └── multiqc_report.html       # combined QC report (FastQC + samtools stats)
├── evidence/
│   └── {sample}.evidence.fa.gz   # clipped reads and mates per somatic site, for manual review
├── plots/
│   ├── novel_insertions_circos.pdf          # circos plot per sample of sites passing rules 1-5
│   ├── inherited_insertions_chromosomes.pdf # inherited (multi) sites over the chromosomes
│   └── snp_blocks.pdf                       # non-reference SNPs per sample, single-mouse sites
├── strain_segments/
│   ├── snps.vcf.gz                          # joint SNP calls of all samples
│   └── tables/
│       ├── snp_bins.tsv                     # non-reference SNP fractions per sample and bin
│       ├── single_mouse_sites.tsv           # single-mouse insertion sites
│       └── cluster_tests.tsv                # clusters of single-mouse sites (only if any)
└── insertions/
    ├── {sample}.isa.tsv                     # chimeric reads with evidence of an IAP insertion
    ├── aggregated_insertions_table.xlsx     # all novel insertion sites, joined with the metadata
    ├── manual_review_audit_table.xlsx       # one row per insertion site, for manual review
    ├── flagged_insertions.xlsx              # audit table with rule 1-5 checks, flag and strain segment
    ├── somatic.pdf                          # sites found in a single mouse
    └── germline.pdf                         # sites found in more than one mouse
```

| File                                   | Description                                                                                                                                                                  |
| -------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `qc/multiqc_report.html`               | Read quality and alignment statistics for all samples.                                                                                                                      |
| `insertions/{sample}.isa.tsv`          | Per-sample output of `isa_hmmer2.py`: clipped reads whose soft-clipped sequence matches the IAP HMM.                                                                        |
| `insertions/aggregated_insertions_table.xlsx` | Novel insertion sites from all samples, with read support per sample and the columns from `metadata.xlsx`. Corresponds to `isa_hmmer2_out.xlsx` in PARTRIDGE.        |
| `insertions/manual_review_audit_table.xlsx`   | Aggregated view of the insertion sites (site name, chromosome, strand, first base, the mouse it was found in, or `multi`, and `n_mice`, the number of samples with the site). Corresponds to `isa.audit.xlsx` in PARTRIDGE. |
| `insertions/flagged_insertions.xlsx`   | The audit table with the output of `flag_novel_insertions.py`: per site, the result of each manual validation rule (LTR coverage, repeats, concordant LTR start, TSD, source LTR pair found with BLAT), the TSD and candidate source element, and a `possible_novel_insertion` flag for sites that pass all rules. Annotation 6, `on_strain_segment`, is TRUE for sites in a cluster of single-mouse sites that lies on a non-reference strain segment of their sample (`cluster_tests.tsv`, thresholds `max_cluster_q` and `min_cluster_odds`); `strain_segment` gives the cluster span, odds ratio and q. These sites are probably inherited, not somatic, but can pass rules 1-5, so the annotation does not change `possible_novel_insertion`. Germline (`multi`) sites are kept but not evaluated. A second sheet, `rules`, explains each rule and lists the parameter values used (set with `flag_novel_insertions: extra` in `config.yaml`). |
| `insertions/somatic.pdf`               | Dot plot of insertion sites found in a single mouse; colour shows log10 of the number of supporting reads.                                                                  |
| `insertions/germline.pdf`              | Same plot for sites found in more than one mouse. This file is empty if no germline sites were found.                                                                       |
| `plots/novel_insertions_circos.pdf`    | One circos plot per sample of the somatic sites in `flagged_insertions.xlsx` that passed all five rules (`possible_novel_insertion`, no rule left unevaluated), without sites marked `on_strain_segment` when `plots: circos_include_strain_segment` is `false`, coloured by strand, one row per `genotype`. Only autosomes and X are drawn; sites on other contigs are counted in the log. |
| `plots/inherited_insertions_chromosomes.pdf` | Inherited (`multi`) sites in `flagged_insertions.xlsx` over the chromosomes; the height of each line is the number of samples with the site (`n_mice`). A placeholder page if there are none. |
| `plots/snp_blocks.pdf` | One row per sample, one column per chromosome: the fraction of informative SNPs (see `strain_segments` in the configuration) that are heterozygous (blue) or homozygous non-reference (black) in each bin, with the sample's single-mouse insertion sites as red ticks. A sample whose bars are raised over several adjacent bins, compared with the other samples, carries a segment from another strain background there. |
| `strain_segments/snps.vcf.gz` | Joint SNP calls (`bcftools mpileup`/`call`) of all samples on the autosomes and X, QUAL >= 30. Off-target and IAP-flanking capture reads give genotypes across the genome. |
| `strain_segments/tables/snp_bins.tsv` | Per sample and bin: informative SNPs genotyped (`called`), heterozygous (`het`) and homozygous non-reference (`hom`), and their fractions. |
| `strain_segments/tables/cluster_tests.tsv` | Only written when a sample has at least `min_sites` single-mouse sites on one chromosome (a cluster). Per cluster: the span from its first to its last site, the sample's heterozygous and homozygous fractions there, the other samples' non-reference fraction over the same span, and a one-sided Fisher's exact test (SciPy) with Benjamini-Hochberg q-values (statsmodels). A large `odds_ratio` and small `q` mean the cluster lies on a segment from another background: its insertions are probably inherited, not somatic. |
| `evidence/{sample}.evidence.fa.gz`     | Per-sample output of `collect_evidence.py` for the somatic sites of that sample: right- and left-clipped sequences and the paired mates of the clipped reads. Germline (`multi`) sites are not included. |

A copy of the Snakemake log of each run is saved to `logs/snakemake/{date}_{time}_snakemake.log`.

## After the workflow: manual review

Before treating single-mouse sites as somatic, check `plots/snp_blocks.pdf` and
`strain_segments/tables/cluster_tests.tsv`; sites in significant clusters are marked
`on_strain_segment` in `flagged_insertions.xlsx`. A cluster of single-mouse sites on a segment from
another strain background (raised heterozygous SNP fraction in that sample only) is most likely a
set of inherited IAP polymorphisms of that strain, which are absent from the reference genome and
from the other mice. Germline-level read support (similar to the sample's shared sites) points the
same way; a somatic insertion is present in few cells and has far fewer molecules.

The workflow gathers the evidence sequences (PARTRIDGE step 4) and pre-screens the candidate
insertions against the step 5 validation rules (`flagged_insertions.xlsx`), but the flag does not
replace manual validation. Start with the sites flagged as `possible_novel_insertion`, check them
using the `evidence/{sample}.evidence.fa.gz` files, and fill in the `classification` column. The
source virus coverage (step 6) is not part of the workflow. See the
[PARTRIDGE README](../README.md) for the annotation criteria and an example.

## Authors

- Niek Wit ([@niekwit](https://github.com/niekwit))

PARTRIDGE was developed by Jeremy Deuel ([jeremydeuel/PARTRIDGE](https://github.com/jeremydeuel/PARTRIDGE)).

## References

> Köster, J., Mölder, F., Jablonski, K. P., Letcher, B., Hall, M. B., Tomkins-Tinch, C. H., Sochat, V., Forster, J., Lee, S., Twardziok, S. O., Kanitz, A., Wilm, A., Holtgrewe, M., Rahmann, S., & Nahnsen, S. _Sustainable data analysis with Snakemake_. F1000Research, 10:33, 10, 33, **2021**. https://doi.org/10.12688/f1000research.29032.2.

> Danecek, P., Bonfield, J. K., Liddle, J., Marshall, J., Ohan, V., Pollard, M. O., Whitwham, A., Keane, T., McCarthy, S. A., Davies, R. M., & Li, H. _Twelve years of SAMtools and BCFtools_. GigaScience, 10(2), giab008, **2021**. https://doi.org/10.1093/gigascience/giab008.

> Virtanen, P., Gommers, R., Oliphant, T. E., et al. _SciPy 1.0: fundamental algorithms for scientific computing in Python_. Nature Methods, 17, 261–272, **2020**. https://doi.org/10.1038/s41592-019-0686-2.

> Seabold, S., & Perktold, J. _statsmodels: Econometric and statistical modeling with Python_. Proceedings of the 9th Python in Science Conference, **2010**. https://doi.org/10.25080/Majora-92bf1922-011.

> Deuel, J. PARTRIDGE: Precise Analysis of retroTransposed replications of IAPs by deep genomic enrichment. https://github.com/jeremydeuel/PARTRIDGE
