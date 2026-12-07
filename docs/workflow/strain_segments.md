# Strain segments

## Why

A site found in only one animal is a candidate somatic insertion. But laboratory colonies are not
always uniformly of the reference strain (C57BL/6J for GRCm39): an animal can carry a chromosome
segment inherited from another strain background. That segment brings its own IAP insertions,
which are polymorphic between strains. They are absent from the reference genome and from the
other animals, so they look like single-animal novel insertions, and they pass the validation
rules because they are real insertions. Two features give them away:

- they cluster along one chromosome segment of one animal;
- their read support is at the germline level of that animal's shared sites, while a somatic
  insertion is present in few cells and has far fewer molecules.

The segment itself is visible in the SNPs: the animal is heterozygous (one copy from the other
strain) or homozygous non-reference at many SNPs in that region, and the other animals are not.

## Method

[`strain_segments.py`](../reference/generated/strain_segments.md):

1. **SNP calling.** Joint calling in all samples with `bcftools mpileup`/`call`, one job per
   chromosome (autosomes and X), reads with MAPQ >= `min_mapq` and bases with quality >=
   `min_baseq`. Capture data have off-target reads and reads in the genome flanking every IAP, so
   there are genotypes across the genome, not only at insertion sites.
2. **Informative SNPs.**
   - Biallelic SNPs with QUAL >= `min_qual`, outside RepeatMasker repeats (in capture data most
     SNPs in repeats are paralogue noise).
   - A genotype counts when the sample has >= `min_dp` reads.
   - The SNP must be genotyped in at least `min_called_frac` of the samples and non-reference in
     1 to `max_nonref_frac` of them. SNPs that are non-reference in most samples are differences
     between the colony and the reference genome and say nothing about which animal carries
     which segment. Both thresholds are fractions, so they scale with the number of samples.
   - SNPs within `site_flank` bp of any insertion site are dropped: next to a junction, LTR
     bases aligned as mismatches would appear as heterozygous SNPs in exactly the animals with the
     insertion.
3. **Bins.** Per sample and `bin_size` bin, the fraction of informative SNPs that are heterozygous
   and homozygous non-reference (`snp_bins.tsv`, `snp_blocks.pdf`).
4. **Cluster tests.** A sample with at least `min_sites` single-animal sites on one chromosome has
   a cluster. Over the span from its first to its last site, the sample's non-reference genotypes
   are compared with those of all other samples pooled, with a one-sided Fisher's exact test
   (SciPy). The p-values of all clusters are corrected with Benjamini-Hochberg (statsmodels).
5. **Annotation.** `flag_novel_insertions.py` marks the sites of clusters with q <=
   `max_cluster_q` and odds ratio >= `min_cluster_odds` as `on_strain_segment` in
   `flagged_insertions.xlsx`.

## Cluster tests

`cluster_tests.tsv` has one row per cluster:

| Column | Meaning |
|---|---|
| `sample`, `chrom` | The sample and chromosome of the cluster. |
| `start`, `end`, `span_mb` | First and last single-animal site of the cluster, and the distance between them. |
| `single_mouse_sites` | Number of single-animal sites in the cluster. |
| `snps` | Informative SNPs in the span. |
| `sample_genotyped` | Of those, the SNPs genotyped in this sample. |
| `sample_frac_het`, `sample_frac_hom` | Fraction of them that are heterozygous / homozygous non-reference in this sample. |
| `others_frac_nonref` | Fraction of the genotypes of all other samples in the same span that are non-reference. |
| `odds_ratio` | How much more often this sample is non-reference in the span than the other samples. |
| `p`, `q` | One-sided Fisher's exact test, and the Benjamini-Hochberg q-value across clusters. |

A large odds ratio with a small q means the cluster lies on a segment from another background in
that sample: its insertions are probably inherited. An odds ratio near 1 means the sample looks
like the others over the span, and the clustering of sites has another cause (or is chance, for a
span covering most of a chromosome). A significant q with a modest odds ratio (below about 2) is a
weak signal: look at the plot and the read support.

## Reading the SNP block plot

One row per sample, one column per chromosome. The bars are the fractions of informative SNPs that
are heterozygous (blue) or homozygous non-reference (black) in each bin, and red ticks are the
sample's single-animal insertion sites.

- A sample whose bars are raised over several adjacent bins, compared with the other samples in
  the same bins, carries a segment from another background there. Mostly blue bars mean one copy
  (heterozygous); black bars mean both copies.
- Red ticks on such a block are probably inherited insertions of that background.
- Raised blocks without red ticks are segments that carry no IAP polymorphism detected here.
- Red ticks spread over the genome on flat bars are the pattern expected for somatic insertions.
- The X chromosome has few SNPs passing the depth filter, especially in males; ignore sparse bars
  there.
