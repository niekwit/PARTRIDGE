# Workflow overview

The Snakemake workflow in `snakemake/` runs PARTRIDGE steps 1-4, the automated pre-screen of the
step 5 rules and a strain-background analysis, from FASTQ files to flagged insertion sites, QC
reports and plots.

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
    and mark sites on a strain segment
    ([`flag_novel_insertions.py`](../reference/generated/flag_novel_insertions.md)).
13. Plots: circos plots of the flagged insertions per sample, inherited insertions over the
    chromosomes, and the non-reference SNP blocks per sample.

Source virus coverage ([step 6](../analysis/steps.md#step-6-measure-source-virus-coverage)) needs
manually validated insertions and is not part of the workflow.

Next: [Set up an analysis](setup.md).
