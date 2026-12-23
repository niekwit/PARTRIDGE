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
├── vaf/
│   ├── source_coverage.xlsx
│   ├── source_coverage_per_sample.xlsx
│   └── vaf.xlsx
├── inheritance/
│   ├── site_support.tsv
│   └── inheritance.xlsx
├── strain_segments/
│   ├── snps.vcf.gz
│   └── tables/
│       ├── snp_bins.tsv
│       ├── single_mouse_sites.tsv
│       └── cluster_tests.tsv     # only when there are clusters
└── plots/
    ├── novel_insertions_circos.pdf
    ├── inherited_insertions_chromosomes.pdf
    ├── snp_blocks.pdf
    └── vaf.pdf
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
    `possible_novel_insertion` for sites that pass rules 1-5. How the `source` is selected
    from the candidates, and what the source columns mean, is explained under
    [Source element](../analysis/validation.md#source-element-rule-5).
  - `on_strain_segment` (TRUE: fails rule 6) and `strain_segment`: sites in a cluster on a
    non-reference strain segment of their sample, see [Strain segments](strain_segments.md).
  - Inherited (`multi`) sites are never flagged. With `vaf: include_multi` (default) they are
    checked on the clipped reads of all samples pooled, to find their `source` for the VAF.
  - The second sheet, `rules`, explains each rule and lists the parameter values used.

`insertions/somatic.pdf`, `insertions/germline.pdf`
: Dot plots of the sites found in one animal and in several animals; colour shows log10 of the
  number of supporting reads. `germline.pdf` is empty when there are no shared sites.

`evidence/{sample}.evidence.fa.gz`
: Output of `collect_evidence.py` for the single-animal sites of a sample: clipped sequences and
  mates, see [step 4](../analysis/steps.md#step-4-gather-evidence-sequences).

## Allele frequencies

The variant allele frequency (VAF) of a site is the number of unique molecules supporting the
insertion (`n` of `aggregated_insertions_table.xlsx`) divided by the number of unique molecules
spanning the outer edges of its source element in the same sample (`source_coverage`), see
[step 6](../analysis/steps.md#step-6-measure-source-virus-coverage). The sites are selected with
the `vaf` settings of `config.yaml`: by default the sites with `possible_novel_insertion` TRUE in
`flagged_insertions.xlsx`, with the BLAT `source` of rule 5, and the inherited sites. With several
equally good candidates (`n_tied_candidates` above 1), `source` is one of them, see
[Source element](../analysis/validation.md#source-element-rule-5).

`vaf/vaf.xlsx`
: One row per site and sample with the columns of the site table, `n`, `score`,
  `source_coverage`, `vaf` and its exact confidence interval (`vaf_ci_lower`, `vaf_ci_upper`,
  `stats::poisson.test`). Inherited sites (`n_mice` > 1) have one row per sample, with `n` = 0 in
  samples without the site. Two checks on each VAF follow; see below for why they are needed.

  | Column | Meaning |
  |---|---|
  | `site_max_vaf` | Highest VAF of the site over all samples. |
  | `carrier` | TRUE if the sample carries the site: `n` > 0 and a VAF of at least `vaf.carrier_fraction` (default 0.05) × `site_max_vaf`. NA for a sample with reads but no VAF (no source coverage), which cannot be judged. |
  | `n_carriers` | Number of carriers of the site, counting the NA ones. Unlike `n_mice`, it leaves out samples with only index-hopped reads. |
  | `single_carrier` | TRUE for an inherited site (`n_mice` > 1) with one carrier: probably a private insertion of that sample, called inherited because of index-hopped reads. Review it like a single-animal site. |
  | `source_identical` | TRUE if the insertion's LTR ends match both LTRs of the source with at least `vaf.identical_min` % identity (default 100; `source_identity` of rule 5). If FALSE, the VAF can be too low. NA for site tables without `source_identity`. |

`vaf/source_coverage.xlsx`
: The site table with `source_coverage` and `vaf_site` (TRUE for the sites used).

`vaf/source_coverage_per_sample.xlsx`
: Coverage of every source element in every sample, to compare capture efficiency between
  samples.

Reading the VAF:
- Inherited sites are germline: about 0.5 (heterozygous) or 1 (homozygous) in the samples that
  carry them. They are a check on the estimate. Sources that are not sequence-identical to the
  inserted copy are captured with a different efficiency, so expect a spread.
- Somatic insertions are present in a fraction of the cells and have a VAF well below 0.5.
- Single-animal sites marked `on_strain_segment` are probably inherited polymorphisms and should
  look like the inherited sites. A single-animal site with a VAF near 0.5 that is not on a strain
  segment can be a de novo germline insertion, present in all cells of that animal.
- Sites without a source (rule 5 failed) get no VAF.
- [Inheritance](#inheritance) combines these readings, per site, with the support in every
  sample and the relations between the mice.

### Index hopping: carriers of inherited sites

On a patterned flow cell (NovaSeq), a small fraction of the reads of one library is assigned to
another sample of the same lane (index hopping). A sample can then have a few molecules (2-5) of
an insertion it does not carry. Such a sample counts towards `n_mice`, so:

- inherited sites seem to occur in more samples than they do, and
- a private insertion of one sample can be called inherited (`multi`) and drop out of the
  single-animal candidates.

In a NovaSeq dataset with 280 inherited sites, hopped reads gave at most 1.4% of the site's
highest VAF and real carriers at least 19% (capture varies between samples, and a heterozygous
carrier has half the VAF of a homozygous one). A sample therefore counts as a carrier only if its VAF is at least 5% of the site's
highest VAF (`vaf.carrier_fraction`). Inherited sites with only one carrier left get
`single_carrier` TRUE and are listed in `logs/partridge/calculate_vaf.log`. These sites were not
flagged (inherited sites never are), so check them against the rules in their evidence and IGV as
for a single-animal site.

Index hopping from libraries of other experiments on the same lane cannot be seen here. A
single-animal site with only a few molecules and a VAF near 0.01 can be such hopped reads too.

### Source match: when the VAF can be too low

The VAF assumes that the insertion is captured as efficiently as its source element, which holds
when the insertion is a copy of a reference element. When no reference element is identical (the
insertion's parent element is missing from the reference, for example in a non-reference strain
background), BLAT picks the closest related element. Mismatches at the LTR ends, where the capture
probes bind, can make the insertion much less efficient to capture than that source, and its VAF
then comes out too low.

In the same dataset, none of 140 inherited sites with an identical source had a VAF below 0.1
in its carriers, but 7 of 140 sites with a non-identical source (median identity 99.2%) had a VAF
below 0.1 in every carrier (Fisher's exact test, p = 0.014). Six of the 7 were at most 98%
identical, so the further the source is from the insertion, the more the VAF can be too low. A low VAF with `source_identical` FALSE is therefore no evidence that
an insertion is somatic. A low VAF with an identical source is more convincing.

## Inheritance

`n_mice` and `multi` say in how many samples a site was **called**. A sample gets a call only when
it has junction reads at both LTR ends, so a mouse that carries an inherited insertion at low
coverage, or with reads at one end only, has no call, and the site looks private (and possibly
somatic) to another mouse. Sharing alone also cannot say whether the mice sharing a site are
related, nor whether a site seen in one mouse could still be inherited.

The inheritance step therefore:

1. counts the molecules of every VAF site in every sample, also where it was not called, from the
   `isa.tsv` reads ([`site_support.py`](../reference/generated/site_support.md)). Reads are
   filtered and collapsed to molecules (UMIs) as for `n`, the VAF numerator, but a sample's
   junctions count towards a site only within `inheritance.window` bp of the site's span, whereas
   `n` sums every junction of the site's single-linkage cluster in `collect_insertions.R`, which can
   reach further. In samples with a call the inheritance step therefore uses `n` from `vaf.xlsx`,
   and the `site_support.py` count only in samples without a call;
2. computes, per site and mouse (replicate samples pooled), the VAF and its exact CI against the
   source coverage of that mouse, and calls the mouse `germline` when the lower CI bound is at
   least `inheritance.germline_min_vaf` (default 0.1), `not_germline` when the upper bound is below
   it, and `undetermined` otherwise. Inherited insertions have a VAF of about 0.5 or 1; index-hopped
   reads and somatic insertions give a few percent. Unlike `carrier` in `vaf.xlsx`, which compares a
   sample with the site's highest VAF, this also works for sites with a low VAF everywhere;
3. combines this with rule 6 and, when `metadata.xlsx` has a [`pedigree`
   sheet](setup.md#optional-relationships-between-the-mice-sheet-pedigree), with how the mice are
   related ([`classify_inheritance.R`](../reference/generated/classify_inheritance.md)).

How the relations are used:

- **Carriers related or not.** A site with a germline copy in a parent and its offspring, or in
  siblings, is inherited. One shared by unrelated mice is an IAP variant segregating in the colony
  or a recurrent artefact.
- **Parents sequenced.** A site with a germline copy in one mouse whose parents were both
  sequenced and lack it was not inherited: it is a new insertion in a parent's germ cells or in the
  early embryo. Before, such a site was indistinguishable from an inherited one.
- **Siblings only.** A site in one mouse can still be inherited: a heterozygous parent passes an
  insertion to each pup with probability 1/2. When k full siblings were tested and lack it, the
  chance that an insertion from one heterozygous parent reached none of them is 0.5^k
  (`p_missed_in_sibs`; Mendelian arithmetic, not a statistical test).

`inheritance/site_support.tsv`
: Molecules (`n`) and junction positions (`n_junctions`) within `inheritance.window` bp of every
  site in every sample.

`inheritance/inheritance.xlsx`
: Sheet `sites`, one row per site:

  | Column | Meaning |
  |---|---|
  | `inheritance_class` | See the table below. |
  | `called_in` | Mice in which the site was called (`collect_insertions.R`). |
  | `germline_mice`, `n_germline_mice` | Mice with a germline copy. |
  | `not_germline_mice`, `undetermined_mice` | Mice without a germline copy, and mice that cannot be judged. |
  | `carrier_relations` | Relations between the pairs of germline mice (pedigree). |
  | `parents` | For a site with one germline mouse: its sire and dam and their status (`not sequenced` when they have no sample). |
  | `n_sibs_not_germline`, `p_missed_in_sibs` | Full siblings tested without a germline copy, and 0.5^k. |
  | `evidence` | The evidence in words: calls without a germline VAF (index hopping), siblings, rule 6, non-identical source. |

  | `inheritance_class` | Meaning |
  |---|---|
  | `inherited (parent)` | Germline copy in a mouse and in one of its parents. |
  | `inherited (family)` | Germline copy in two or more related mice. |
  | `shared (unrelated)` | Germline copy in two or more unrelated mice: a variant segregating in the colony, or a recurrent artefact. |
  | `shared` | Germline copy in two or more mice whose relation is unknown: no `pedigree` sheet, or a mouse neither in it nor named as a sire or dam. |
  | `germline (not in parents)` | Germline copy in one mouse; both parents sequenced and without it: a new germline insertion. |
  | `inherited (strain segment)` | Germline copy in one mouse, on a strain segment (rule 6). |
  | `germline (one carrier)` | Germline copy in one mouse only: inherited from a parent that was not sequenced, or new. |
  | `recurrent (low VAF)` | No germline copy; called in two or more mice, each below germline level: a recurrent artefact, or an inherited insertion whose VAF is too low (non-identical source). |
  | `somatic` | No germline copy; called in one mouse, with a VAF below germline level. |
  | `undetermined` | Neither could be decided (no source coverage, or a CI spanning the threshold). |

  Sheet `mice`: one row per site and mouse with `n` (from `vaf.xlsx` in samples with a call,
  otherwise from `site_support.tsv`), `source_coverage`, `vaf`, its CI, `status` and `called`.
  Sheet `kinship_check`: for every pair of mice, the germline copies they share among the sites
  with a germline copy in two or more, but not all, mice, the Jaccard index (empty when there is
  no such site, e.g. with two mice) and the pedigree relation.
  Related mice should share more; a pair that shares far more or less than its relation suggests
  points to a sample swap or a pedigree error. Sheet `classes`: the classes and the parameters of
  the run.

A non-identical source (`source_identical` FALSE) can make a VAF too low (see
[Source match](#source-match-when-the-vaf-can-be-too-low)): a `somatic` or `recurrent (low VAF)`
site with that note is weaker evidence than one with an identical source.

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
: One circos plot per sample of the single-animal sites that passed rules 1-5, coloured by
  strand, one row per `genotype`. With `plots: circos_apply_rule6` (default `true`), sites that
  fail rule 6 (`on_strain_segment`) are left out. The `source` element of each site (rule 5)
  is drawn as a triangle and linked to the site by an arrow in the site's strand colour: solid
  when it is the only candidate (`source_unique`), dashed when it is the first-ranked of several
  (the others, in `source_candidates`, are not drawn). When candidates tie on score
  (`n_tied_candidates` above 1), the drawn one is an arbitrary pick among them, see
  [Source element](../analysis/validation.md#source-element-rule-5). The panel title gives the number of sites and how many of
  them have a unique source. Sites are drawn on the autosomes and X; Y is added when a source lies on it.

`plots/inherited_insertions_chromosomes.pdf`
: Inherited (`multi`) sites over the chromosomes; the height of each line is the number of samples
  with the site.

`plots/vaf.pdf`
: VAF of the sites in three groups: somatic candidates, single-animal sites on a strain segment,
  and inherited sites in their carriers (`carrier` TRUE; samples with only index-hopped reads are
  left out). A fourth group, inherited sites with one carrier (`single_carrier`), is added when
  there are any. One point per site and sample with its confidence interval, on a log scale, with
  the median per group and dashed lines at 0.5 and 1. Points are coloured by the sample's
  genotype (from `metadata.xlsx`, WT first). Circles have an identical source, triangles do not
  (`source_identical`), so a low VAF can be judged by both. The caption counts the rows that are not shown.
  See [Allele frequencies](#allele-frequencies) for how to read it.

`plots/snp_blocks.pdf`
: Non-reference SNP fractions per sample and chromosome, with the single-animal sites, see
  [Strain segments](strain_segments.md#reading-the-snp-block-plot).

## QC

`qc/multiqc_report.html`
: Read quality and alignment statistics of all samples.

`qc/ervk_enrichment_qc.csv`, `qc/ervk_enrichment_qc.pdf`
: Per sample, the percentage of all reads that are clean, unclipped hits on known ERVK elements:
  a measure of capture efficiency.
