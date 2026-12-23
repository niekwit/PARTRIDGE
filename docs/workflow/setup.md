# Set up an analysis

## Analysis directory

Clone the repository once (see [Installation](../installation.md)). It holds the workflow
(`snakemake/workflow/`) and the PARTRIDGE scripts it calls (`partridge/`, `scripts/`,
`resources/iap.hmm`).

Run each analysis in its own directory outside the repository. It only needs `config/` and
`reads/`; the workflow and scripts are used from the clone and are not copied. Start from the
example configuration:

```bash
mkdir -p my_analysis/reads
cp -r /path/to/PARTRIDGE/snakemake/config my_analysis/
```

```text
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

`reads/` holds paired-end gzipped FASTQ files named `{sample}_R1_001.fastq.gz` and
`{sample}_R2_001.fastq.gz`, where `{sample}` is an `Expt.ID` in `config/metadata.xlsx`.

The workflow finds the PARTRIDGE scripts relative to its Snakefile, so keep `snakemake/workflow/`
inside the clone; a copy of `workflow/` on its own does not work.

## Sample metadata: `config/metadata.xlsx`

One row per sample, with at least these columns:

| Column | Description |
|---|---|
| `Expt.ID` | Sample name; must match the FASTQ file prefix in `reads/`. |
| `mouse` | Animal identifier. Sites found in more than one animal are classified as inherited (`multi`). |
| `genotype` | Genotype of the animal. Each genotype is one row of `plots/novel_insertions_circos.pdf`; `WT` comes first if present. |

Extra columns (for example tissue) are kept and joined to the aggregated insertions table.

| mouse | Expt.ID | genotype |
|---|---|---|
| M1 | sampleA | WT |
| M2 | sampleB | KO |

### Optional: relationships between the mice (sheet `pedigree`)

A second sheet named `pedigree`, one row per mouse, tells the workflow how the mice are related.
It is used only by the [inheritance classification](output.md#inheritance); without it every
relation is unknown and that step still runs.

| Column | Description |
|---|---|
| `mouse` | Animal identifier, as in the `mouse` column of the sample sheet. |
| `sire`, `dam` | The parents (optional). A parent needs no row of its own and need not be sequenced; a sequenced parent is one of the `mouse` values of the sample sheet. |
| `litter` | Litter identifier (optional). Mice of one litter count as full siblings (one sire per litter is assumed). Enough when the parents are unknown. |
| `sex` | `M` or `F` (optional); checked against `sire` and `dam`. |

| mouse | sire | dam | litter | sex |
|---|---|---|---|---|
| M1 | S1 | D1 | L1 | M |
| M2 | S1 | D1 | L1 | F |
| S1 | | | | M |

The workflow stops when a mouse is listed twice, is its own parent or ancestor, has the same sire
and dam, when a litter has more than one sire or dam, or when the sex does not fit the parent
role. A sequenced mouse that has no row of its own but is named as a sire or dam is known as that
parent. Sequenced mice that are neither in a row nor named as a parent get a warning; their
relations are unknown.

## Configuration: `config/config.yaml`

| Key | Description | Default |
|---|---|---|
| `genome` | Reference genome: `mm39` (GRCm39), `mm38` (GRCm38), `hg38` or `hg19`. PARTRIDGE was developed for `mm39`. | `mm39` |
| `ensembl_genome_build` | Ensembl release of the genome FASTA. | `115` |
| `reference.fasta` | Local FASTA (gzipped or not) instead of the Ensembl genome download. Its chromosome names must be Ensembl-style (`1`, `X`, no `chr`). | `""` (download) |
| `reference.repeat_mask` | Local UCSC RepeatMasker table (`rmsk.txt` format, gzipped or not) instead of the UCSC download, with the same chromosomes as `reference.fasta`. | `""` (download) |
| `trim_galore_args` | Extra arguments for Trim Galore. | `--illumina -q 20` |
| `bwa_mem2_args` | Extra arguments for `bwa-mem2 mem`. Use `-Y` (soft clipping of supplementary alignments), so the LTR part of junction reads is kept. Do not combine `-Y` with a large `-c`: bwa-mem2 can stall. | `-Y` |
| `hmmer2_args.chunk_size` | Records per multiprocessing chunk of `isa_hmmer2.py`. | `100` |
| `collect_insertions.merge_distance` | Sites in different samples on the same chromosome and strand whose coordinates differ by at most this many bp are merged into one site (`0`: only identical coordinates). | `5` |
| `flag_novel_insertions.extra` | Extra arguments for `flag_novel_insertions.py`, e.g. to change rule thresholds (`--min-ltr-len`, `--min-tsd`, `--max-tsd`, `--min-identity`, `--max-discordant-frac`). See [the options](../reference/generated/flag_novel_insertions.md). | `""` |
| `vaf.site_table` | Site table for the VAF. Empty: `results/insertions/flagged_insertions.xlsx`. After manual validation: your validated audit table, with `classification` and `source` columns. | `""` |
| `vaf.classification_column` | TRUE/FALSE column of the site table that selects the sites (`classification` for a validated audit table). | `possible_novel_insertion` |
| `vaf.include_multi` | Also estimate the VAF of inherited sites in every sample, as a germline control; their source is found on the reads of all samples pooled. | `true` |
| `vaf.conf_level` | Confidence level of the VAF interval. | `0.95` |
| `vaf.carrier_fraction` | A sample carries an inherited site only if its VAF is at least this fraction of the site's highest VAF. Lower VAFs come from index hopping (see [Allele frequencies](output.md#allele-frequencies)). | `0.05` |
| `vaf.identical_min` | BLAT identity (%) of the insertion's LTR ends to its source at or above which the source counts as identical (`source_identical`). | `100` |
| `inheritance.germline_min_vaf` | A mouse carries a germline copy of a site when the lower CI bound of its VAF is at least this, and none when the upper bound is below it (see [Inheritance](output.md#inheritance)). | `0.1` |
| `inheritance.window` | In samples without a call, junctions up to this many bp outside a site's span count towards its molecules (samples with a call use `n` from `vaf.xlsx`). | `20` |
| `plots.circos_apply_rule6` | Apply [rule 6](../analysis/validation.md#rule-6-not-on-a-strain-segment) in `novel_insertions_circos.pdf`: leave out sites marked `on_strain_segment` (probably inherited, see [Strain segments](strain_segments.md)). `false` draws every site that passed rules 1-5. Configs with the old key `circos_include_strain_segment` (the opposite) still work. | `true` |
| `strain_segments` | SNP calling and filter settings of the strain-segment analysis, see below. | |
| `ervk_qc.max_mismatches` | Maximum edit distance (NM tag) for a read to count as fully matching the reference in the ERVK enrichment QC. | `2` |
| `ngs_tracker` | Optional registration of the run with an NGS Tracker server. | disabled |

### `strain_segments`

| Key | Description | Default |
|---|---|---|
| `chromosomes` | Chromosomes to call SNPs on (Ensembl names). | autosomes and `X` |
| `min_mapq`, `min_baseq` | Minimum read mapping quality and base quality for SNP calling. | `30`, `20` |
| `min_qual` | Minimum SNP QUAL. | `50` |
| `min_dp` | Minimum reads for a sample's genotype to count. | `8` |
| `min_called_frac` | A SNP is informative when genotyped in at least this fraction of samples... | `0.75` |
| `max_nonref_frac` | ...and non-reference in at most this fraction of samples (at least one). | `0.33` |
| `bin_size` | Bin size (bp) of `snp_bins.tsv` and `snp_blocks.pdf`. | `5000000` |
| `min_sites` | Single-animal sites on one chromosome of one sample that make a cluster. | `5` |
| `site_flank` | SNPs within this many bp of any insertion site are dropped, so mismatches at insertion junctions are not counted as SNPs. | `1000` |
| `max_cluster_q`, `min_cluster_odds`, `min_density_fold` | A cluster marks its sites `on_strain_segment` when its SNP q is at most `max_cluster_q` and either its odds ratio is at least `min_cluster_odds`, or its site density is at least `min_density_fold` times the sample's genome-wide density (density q at most `max_cluster_q`). See [Strain segments](strain_segments.md#method). | `0.05`, `2`, `10` |
