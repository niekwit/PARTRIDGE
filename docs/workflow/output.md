# Output

Results are written to `results/`, downloaded and generated reference files to `resources/`, and
logs to `logs/`.

```text
results/
├── fastqc/                       # FastQC reports of the raw reads
├── trimmed/
│   ├── {sample}_R{1,2}.fastq.gz  # trimmed reads
│   └── reports/                  # Trim Galore reports
├── mapped/
│   ├── {sample}.bam              # coordinate-sorted alignments, read group {sample}
│   ├── {sample}.bam.bai
│   └── {sample}.fully_matched.bw # fragment coverage of unclipped, low-mismatch reads
├── qc/
│   ├── samtools_stats/{sample}.txt
│   ├── ervk_enrichment_qc.csv    # % of reads that are clean hits on known ERVK elements
│   ├── ervk_enrichment_qc.pdf
│   └── multiqc_report.html
├── insertions/
│   ├── {sample}.isa.tsv
│   ├── aggregated_insertions_table.xlsx
│   ├── manual_review_audit_table.xlsx
│   ├── flagged_insertions.xlsx
│   ├── somatic.pdf
│   └── germline.pdf
├── evidence/
│   └── {sample}.evidence.fa.gz
├── strain_segments/
│   ├── snps.vcf.gz
│   └── tables/
│       ├── snp_bins.tsv
│       ├── single_mouse_sites.tsv
│       └── cluster_tests.tsv     # only when there are clusters
└── plots/
    ├── novel_insertions_circos.pdf
    ├── inherited_insertions_chromosomes.pdf
    └── snp_blocks.pdf
```

## Insertions

`insertions/{sample}.isa.tsv`
: Output of `isa_hmmer2.py`: reads whose soft-clipped sequence matches the IAP HMM.

`insertions/aggregated_insertions_table.xlsx`
: Insertion sites of all samples, one row per site and sample, with read support and the columns
  of `metadata.xlsx`. Corresponds to `isa_hmmer2_out.xlsx` of the standalone analysis.

`insertions/manual_review_audit_table.xlsx`
: One row per site: name, chromosome, strand, first base, the sample it was found in (or `multi`)
  and `n_mice`, the number of samples with the site. Corresponds to `isa.audit.xlsx`.

`insertions/flagged_insertions.xlsx`
: The audit table with the output of `flag_novel_insertions.py`.
  - One column per validation rule (TRUE/FALSE), the TSD, candidate source elements, and
    `possible_novel_insertion` for sites that pass all rules.
  - `on_strain_segment` (annotation 6) and `strain_segment`: sites in a cluster on a
    non-reference strain segment of their sample, see [Strain segments](strain_segments.md).
  - Inherited (`multi`) sites are kept but not evaluated.
  - The second sheet, `rules`, explains each rule and lists the parameter values used.

`insertions/somatic.pdf`, `insertions/germline.pdf`
: Dot plots of the sites found in one animal and in several animals; colour shows log10 of the
  number of supporting reads. `germline.pdf` is empty when there are no shared sites.

`evidence/{sample}.evidence.fa.gz`
: Output of `collect_evidence.py` for the single-animal sites of a sample: clipped sequences and
  mates, see [step 4](../analysis/steps.md#step-4-gather-evidence-sequences).

## Strain segments

`strain_segments/snps.vcf.gz`
: Joint SNP calls of all samples on the autosomes and X (`bcftools mpileup`/`call`, QUAL >= 30).
  Off-target and IAP-flanking capture reads give genotypes across the genome.

`strain_segments/tables/snp_bins.tsv`
: Per sample and bin: informative SNPs genotyped (`called`), heterozygous (`het`) and homozygous
  non-reference (`hom`), and their fractions.

`strain_segments/tables/single_mouse_sites.tsv`
: The single-animal insertion sites with their read support.

`strain_segments/tables/cluster_tests.tsv`
: Only written when a sample has at least `min_sites` single-animal sites on one chromosome. One
  row per cluster, see [Strain segments](strain_segments.md#cluster-tests).

## Plots

`plots/novel_insertions_circos.pdf`
: One circos plot per sample of the single-animal sites that passed all five rules, coloured by
  strand, one row per `genotype`. Sites marked `on_strain_segment` are left out when
  `plots: circos_include_strain_segment` is `false`. Only autosomes and X are drawn.

`plots/inherited_insertions_chromosomes.pdf`
: Inherited (`multi`) sites over the chromosomes; the height of each line is the number of samples
  with the site.

`plots/snp_blocks.pdf`
: Non-reference SNP fractions per sample and chromosome, with the single-animal sites, see
  [Strain segments](strain_segments.md#reading-the-snp-block-plot).

## QC

`qc/multiqc_report.html`
: Read quality and alignment statistics of all samples.

`qc/ervk_enrichment_qc.csv`, `qc/ervk_enrichment_qc.pdf`
: Per sample, the percentage of all reads that are clean, unclipped hits on known ERVK elements:
  a measure of capture efficiency.
