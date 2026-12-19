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
: The source element is found with BLAT, see [Source element](#source-element-rule-5) below.

### Source element (rule 5)

A new IAP copy comes from a full-length element elsewhere in the genome, its source. The two LTRs
of an element are identical when it integrates, and a new copy has the LTR sequence of its
source. Rule 5 looks for a full-length element with that LTR sequence.

**Query.** The clipped reads at the two breakpoints carry the two outer ends of the inserted
element, one LTR terminus each: the right clip at the left breakpoint and the left clip at the
right breakpoint. The query is the right-clip consensus directly followed by the left-clip
consensus, at most 150 bp of each (`--max-query-side`). Every LTR in the genome contains both ends, so the query aligns to an LTR as
one hit with a gap, which skips the middle of the LTR. A full-length element has two LTRs and so
gives two hits a few kb apart. With longer clips the two ends would overlap inside the LTR and
lower the identity of the true source below the threshold.

**Selection**, with the defaults of `flag_novel_insertions.py`:

1. **Align.** BLAT aligns the query to the genome (`--blat-args`, default `-minIdentity=90`).
2. **Qualifying hits.** A hit qualifies with an identity above 93% (`--min-identity`, computed
   as on the UCSC BLAT web page), covering at least 90% of the query (`--min-query-cov`), and
   spanning at most 1000 bp of genome (`--max-hit-span`). The span limit removes alignments
   stretched over hundreds of kb, which are not LTRs.
3. **Best hits.** The qualifying hits that score within 1% of the highest score
   (`--score-tolerance`). Near-equal hits are kept together, so a point of BLAT score does not
   decide between two copies.
4. **Candidate elements.** A best hit is paired with every other qualifying hit on the same
   chromosome and strand that starts 2-8 kb away (`--pair-min`, `--pair-max`): the two LTRs of one
   full-length element. Only one of the two hits needs to be a best hit. Each such pair is a
   candidate source, spanning both LTRs. A best hit without a partner (a solo LTR, or an element
   without its other LTR) gives no candidate. Rule 5 passes when there is at least one candidate.
5. **Ranking.** Candidates are ranked by the summed BLAT score of their two LTR hits. The first
   is `source`. Candidates with equal scores are put in order of chromosome name, compared as
   text (1, 10, 11, ..., 19, 2, 3, ..., X), and then position. That order says nothing about which
   copy is the source.
6. **Edges.** BLAT edges can lie a few bp inside the element: LTR bases that match the genome at
   the insertion site are aligned to the genome there and are missing from the query. With
   `--rmsk`, each outer edge of a candidate is moved to the edge of a RepeatMasker record within
   20 bp (`--snap-max`). Exact edges matter for [step 6](steps.md#step-6-measure-source-virus-coverage),
   which counts reads across them.

**Columns.**

| Column | Meaning |
| --- | --- |
| `source` | The first-ranked candidate, `chrom:start-end` (1-based, both LTRs). |
| `n_source_candidates` | Number of candidates. |
| `source_unique` | TRUE when there is exactly one candidate. |
| `source_candidates` | The candidates in rank order, with strand, at most 20 (`--max-candidates`). |
| `source_score` | Summed BLAT score of the two LTR hits of `source`. |
| `source_candidate_scores` | The summed scores of the candidates in `source_candidates`, in the same order. |
| `n_tied_candidates` | Number of candidates, `source` included, with the same score as `source`. |
| `source_identity` | Identity (%) of the query to `source`: the lower of its two LTR hits, not rounded (it is compared with `vaf: identical_min`). |
| `source_ltr_identities` | The identities of both LTR hits of `source`, rounded to 0.1. |
| `source_edges` | Where the edges of `source` come from: `rmsk`, `BLAT`, or one of each (left/right). |
| `best_hit`, `best_hit_identity`, `best_hit_query_cov` | The best single hit. It is often another element, such as a solo LTR: do not read it as the source. |

**Reading the result.**

- `source_unique` TRUE: only one full-length element pairs with the best hits. It is the most
  likely source in the reference genome.
- `source_unique` FALSE, `n_tied_candidates` 1: the other candidates also contain a best hit, but
  `source` has the highest summed score. It is the most likely source; the gap to the next score
  in `source_candidate_scores` shows how clear its lead is. A BLAT score point is about one base,
  and the lead is often only 1-2 points: check the others too.
- `n_tied_candidates` above 1: several elements match equally well, for example copies of one
  young IAP subfamily. `source` is an arbitrary pick among them, chosen by chromosome name. BLAT
  cannot tell which of them is the source.

Ties are common. In one dataset of 13 mice, 90 of the 103 flagged sites had more than one
candidate: 56 had tied candidates (up to 46), and 34 a first-ranked candidate with a lead of 1-10
score points (median 2). Of 280 inherited sites with a source, 149 had tied candidates. Because
of the order by name, the arbitrary picks fell mostly on chromosomes 1, 10 and 11.

Check every candidate before designing primers. The workflow uses `source` for the source
coverage of [step 6](steps.md#step-6-measure-source-virus-coverage), so with tied candidates the
VAF comes from one of several equally good copies, chosen by chromosome name; another of them
could give a different source coverage. The circos plot
(`plots/novel_insertions_circos.pdf`) links each site to `source`, with a dashed line when there
is more than one candidate.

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
special case is counted as a single unique source. `flag_novel_insertions.py` does not merge such
elements: it lists both in `source_candidates` with `source_unique` FALSE, and when they score the
same (`n_tied_candidates` 2) it picks one by chromosome name.
