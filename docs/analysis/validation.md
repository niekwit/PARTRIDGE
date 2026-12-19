# Validation rules

A candidate site is accepted as a novel insertion when it meets all five rules:

1. At least one supporting read with more than 20 bp of LTR sequence on each end of the insertion.
2. The insertion is not in an obviously repetitive region.
3. No reads have discordant LTR start points.
4. There is a target site duplication (TSD) of more than 2 and less than 30 bp.
5. Both LTR ends map to the same LTR in the reference genome (more than 93% identity), and that
   LTR is part of an LTR pair 2-8 kb apart: the source element.

Start from `isa.audit.xlsx` (or `manual_review_audit_table.xlsx` in the workflow), and add columns
for the outcome, whether the source could be identified uniquely, a `classification` column
(TRUE for validated insertions) and a `source` column for [step 6](steps.md#step-6-measure-source-virus-coverage).

## Automated pre-screen

[`flag_novel_insertions.py`](../reference/generated/flag_novel_insertions.md) checks all five rules,
and [rule 6](#rule-6-not-on-a-strain-segment) when given the strain-segment clusters, for every
candidate somatic site and writes the audit table back with one column per rule, the
TSD, a candidate `source` and a `possible_novel_insertion` flag. No site is removed, and the flag
does not replace the manual review: use it to decide which sites to look at first.

```bash
python partridge/flag_novel_insertions.py --audit-xlsx isa.audit.xlsx \
  --bam sampleA.bam --sample sampleA \
  --genome mm39.fa --blat-db mm39.2bit --rmsk rmsk.txt.gz \
  --output isa.audit.flagged.xlsx
```

Rule 5 needs [BLAT](https://genome.ucsc.edu/goldenPath/help/blatSpec.html); a `.2bit` genome
(`--blat-db`) is much faster than FASTA. Rule 2 needs a RepeatMasker annotation, such as UCSC
`rmsk.txt.gz`. An `.xlsx` output has a second sheet, `rules`, that explains each rule and lists
the parameter values used.

Some rules are applied as follows:

Rule 2
: Fails only for sites in an IAP or another ERVK element (`--repeat-pattern`, default
  `IAP|ERVK`). Validated insertions often lie in LINEs, SINEs, MaLR LTRs or DNA transposons; these
  are listed in `overlapping_repeats` but do not fail the rule. `--repeat-pattern .` makes any
  repeat fail.

Rule 3
: A site passes when at most 10% of its clipped reads are discordant (`--max-discordant-frac`, 0
  for the strict rule). With hundreds to thousands of clipped reads per site a few discordant ones
  are alignment noise; published validated sites have up to 8.6%.

Rule 4
: The TSD is taken from where the clipped reads meet the genome. A base at the LTR terminus that
  happens to match the genome is counted as part of the TSD, so it can be 1-2 bp longer than the
  true one.

Rule 5
: At most 150 bp of each LTR end is used (`--max-query-side`); with long reads the two ends
  otherwise overlap inside the LTR and the identity of the true source drops below 93%. Sources
  scoring within 1% of the best (`--score-tolerance`) are all listed in `source_candidates`, and
  `source_unique` is FALSE when there is more than one. Check them all before designing primers.
  `source_identity` is the BLAT identity of the insertion's LTR ends to the source (the lower of
  its two LTR hits, both in `source_ltr_identities`). `best_hit` and `best_hit_identity` describe
  the best single hit, which is often another element, such as a solo LTR: do not read them as
  the identity of the source.

### Rule 6: not on a strain segment

With `--cluster-tests` (`cluster_tests.tsv` from
[`strain_segments.py`](../reference/generated/strain_segments.md), run by the Snakemake workflow),
`on_strain_segment` marks single-animal sites in a cluster on a chromosome segment from a
non-reference strain background in that animal. These sites are real insertions and can pass
rules 1-5, but they are probably inherited IAP polymorphisms of the other strain, not somatic
insertions, and fail rule 6. Rule 6 does not change `possible_novel_insertion`: the VAF of these
sites, which should look like that of inherited sites, is the evidence that they are inherited,
so the workflow keeps them in the VAF step and applies rule 6 per output instead (the circos plot,
`plots: circos_apply_rule6`). Filter on both columns to count somatic sites. See
[Strain segments](../workflow/strain_segments.md).

## Manual validation with the evidence file

Use the evidence file from [step 4](steps.md#step-4-gather-evidence-sequences). An example of a
genuine insertion:

```text
@chr16:93993165-93993171 (-)
>RIGHT_CLIP
TGTTATTCGACGCGTTCTCACGACCGGCCAGGAA
TGTTATTCGACGCGTTCTCACGACCGGCCAGGAAGAACACCACAGACC
TGTTATTCGACGCGTTCTCACGACCGGCCAGGAAGAACACCACAGACC
TGTTATTCGACGCGTTCTCACGACCGGCCAGGAAGAACACCACAGACC
GAGACTGTTATTCGACGCGTTCTCACGACCGGCCAGGAAGAACACCACAGACC
TGTTATTCGACGCGTTCTCACGACCGGCCAGGAAGAACACCACAGACCAGAATCTTCTGCGACAAAGCTTTATTCTTACATCT
>LEFT_CLIP
GGCTCATGCGCAGATTATTTGTTTACCAACTTAGAACACAGGATGTCAGCGCCATCTTGTGACGGCGAATGTGGGGGCGGCTTCCCACA
GGCTCATGCGCAGATTATTTGTTTACCAACTTAGAACACAGGATGTCAGCGCCATCTTGTGACGGCGAATGTGGGGGCGGCTTCCCACA
>LEFT_MATE
CTGTGTTACGGGAACCTTATAACCTTGATTCGCAGTTCTGGTTCTGGAATGAGGTATCCCTCCTGCGCCAGTCCGGAGTTTTTTCTCGTCCCGGATTTTCTCGTCCCGGGTTTCGGCACCAATTGTTATTCGACGCGTTCTCACGACCGGC
TTCTGAGTTGTCCTTGGCATGCGGTCAAGATGTCACTTTGTATTGCATTTTGAAATGTCTGATGTGGGAAGCCGCCCCCACATTCGCCGTCACAAGATGGCGCTGACATCCTGTGTTCTAAGTTGGTAAACAAATAATCTGCGCATGAGCC
>RIGHT_MATE
```

Six identical sequences starting with `TGTTATT...` are clipped to the right (one has a few extra
bases clipped by the aligner), and the left-clipped sequences end with `...CGGCTTCCCACA`.

To find the source element (rule 5), paste the longest `RIGHT_CLIP` sequence directly followed by
the `LEFT_CLIP` sequence into [UCSC BLAT](https://genome.ucsc.edu/cgi-bin/hgBlat) with the mm39
genome. If the alignment is not unique, the mate sequences can help. For this example:

```text
QUERY   SCORE START   END QSIZE IDENTITY  CHROM  STRAND  START       END   SPAN
-------------------------------------------------------------------------------
YourSeq   171     1   172   172   100.0%  chr2   -    84335554  84335888    335
YourSeq   171     1   172   172   100.0%  chr2   -    84340431  84340765    335
YourSeq   171     1   172   172   100.0%  chr3   +    60397294  60397628    335
YourSeq   171     1   172   172   100.0%  chr3   +    60402171  60402505    335
YourSeq   169     1   172   172    99.5%  chr2   -   154201119 154201512    394
...
```

There are four 100% hits covering the whole query, in two pairs about 5 kb apart: each pair is
the two LTRs of one element. One element lies in the *Gm13710* gene on chr3, the other near
*Mbnl1* on chr2. The two are 100% identical, so the source cannot be decided between them; this
special case is counted as a single unique source.
