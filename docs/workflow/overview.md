# Workflow overview

The Snakemake workflow in `snakemake/` runs PARTRIDGE steps 1-4, the automated pre-screen of the
step 5 rules, a strain-background analysis and step 6 (allele frequencies), from FASTQ files to
flagged insertion sites with their VAF, QC reports and plots.

1. Download the reference genome from Ensembl.
2. Build the `bwa-mem2` index.
3. Quality control of the raw reads (`FastQC`).
4. Adapter and quality trimming (`Trim Galore`).
5. Alignment to the reference genome and coordinate sorting (`bwa-mem2`, `samtools`).
6. Alignment statistics (`samtools stats`) and a QC report (`MultiQC`).
7. ERVK enrichment QC: the fraction of reads that are clean, unclipped hits on known ERVK elements
   (UCSC RepeatMasker), a measure of capture efficiency
   ([`ervk_enrichment_qc.py`](../reference/generated/ervk_enrichment_qc.md)).
8. Extract reads with evidence of an IAP insertion per sample (`hmmpress`,
   [`isa_hmmer2.py`](../reference/generated/isa_hmmer2.md)).
9. Combine the insertion sites of all samples and split them into sites found in one animal and
   sites found in several ([`collect_insertions.R`](../reference/generated/collect_insertions.md)).
10. Collect the clipped sequences and mates of each single-animal site for manual review
    ([`collect_evidence.py`](../reference/generated/collect_evidence.md)).
11. Detect chromosome segments from a non-reference strain background: joint SNP calling in all
    samples (`bcftools`), non-reference SNP fractions per sample, and a test of whether clusters
    of single-animal sites lie on such a segment
    ([`strain_segments.py`](../reference/generated/strain_segments.md)).
12. Check every single-animal site against validation rules 1-5, flag possible novel insertions,
    and mark sites on a strain segment (rule 6, not part of the flag)
    ([`flag_novel_insertions.py`](../reference/generated/flag_novel_insertions.md)). Inherited
    sites are checked too, on the reads of all samples pooled, to find their source element, but
    never flagged.
13. Estimate the variant allele frequency (VAF) of the flagged and the inherited sites from the
    coverage of their source element
    ([step 6](../analysis/steps.md#step-6-measure-source-virus-coverage),
    [`cluster_source_coverage.R`](../reference/generated/cluster_source_coverage.md),
    [`calculate_vaf.R`](../reference/generated/calculate_vaf.md)). The carriers of inherited
    sites are counted without samples that have only index-hopped reads, and each VAF is marked by
    whether its source is identical to the insertion.
14. Classify every VAF site as inherited, germline or somatic: count its molecules in every
    sample, also where it was not called
    ([`site_support.py`](../reference/generated/site_support.md)), decide per mouse whether its
    VAF is at germline level, and, with a pedigree, use how the carriers are related
    ([`classify_inheritance.R`](../reference/generated/classify_inheritance.md), see
    [Inheritance](output.md#inheritance)).
15. Plots: circos plots of the flagged insertions and their sources per sample, inherited
    insertions over the chromosomes, the non-reference SNP blocks per sample, and the VAF by group.

The VAF in the workflow uses the automated flag and the BLAT source of rule 5. After manual
validation, rerun it on the validated sites, see [After the workflow](review.md).

Next: [Set up an analysis](setup.md).
