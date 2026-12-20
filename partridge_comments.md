PARTRIDGE is a pipeline for detecting somatic retrotransposon (IAP endogenous retrovirus) insertion sites from targeted/hybridization-capture paired-end sequencing data, likely in mouse genomes (mm39/GRCm39 reference implied by bwa-index-mm39, chr naming).

The processing chain, as implemented:

make_bams.sh — aligns fastq reads with bwa-mem2 against a mouse reference index and produces coordinate-sorted BAMs.

isa_hmmer2.py — the core detection step. For each read in a BAM, it looks at soft-clipped bases (cigar.py parses CIGAR strings), and uses pyhmmer with an HMM profile (resources/iap.hmm, built from IAP LTR sequences) to test whether the clipped portion matches an IAP LTR end (5' or 3', forward or reverse). Reads passing quality/consistency filters (MAPQ, clip-alignment side agreement, model-border exactness) are reported as candidate insertion breakpoints in a TSV (insertion.py/ReportedBreakpoint), using multiprocessing to parallelize across read chunks.

03_collect_insertions.Rmd — aggregates the per-sample TSVs, clusters nearby breakpoints (150bp bins), keeps only breakpoints seen at both LTR ends with high MAPQ, joins against a metadata table, and produces summary plots/Excel audit files distinguishing likely somatic (single-mouse) vs. germline (multi-mouse) insertions.

collect_evidence.py — for a given sample/BAM, pulls out the actual clipped sequences and mate-pair reads flanking each candidate breakpoint, writing a non-standard FASTA-like file used for manual visual/BLAT-based verification that the breakpoint is a genuine LTR-flanked insertion.

06_cluster_source_coverage.R — for manually-confirmed insertions, computes sequencing depth over the source IAP locus (the germline copy the insertion originated from) by parsing samtools view output directly and counting unique barcoded reads overlapping the LTR ends; this is used to estimate variant allele frequency of the somatic insertion relative to the fixed source copy.

Supporting modules (qualityseq.py, consensus.py, revcomp.py) build consensus sequences from clipped reads with base-quality weighting, and find_source_locus.py/extract_sequences.py are partially-built (one has a stray exit(0) dead-coding most of the file) alternative/experimental takes on multi-mapping resolution and sequence extraction that aren't part of the main path.

Net effect: it's a somatic transposon insertion-calling and allele-fraction-estimation pipeline built around HMM-based LTR-junction detection in clipped reads, with a substantial manual-curation step in the middle.





Do you think the manual-curation step could be automated?
Yes, mostly. Looking at the five curation rules: 1 (clip length), 3 (breakpoint consistency), and 4 (TSD size) are already fully computable from data the pipeline already produces (bp.delta, mapq, breakpoint positions) — those could be turned into automatic filters with zero new dependencies. Rule 2 (not in a repetitive region) just needs a RepeatMasker/rmsk BED intersection, which is a standard lookup. Rule 5 (source LTR identification) is currently done by manually pasting sequences into UCSC BLAT, but that's really just a local alignment step — swapping in command-line BLAT or minimap2 against the reference genome would automate the "which LTR pair, >93% identity, 2-8kb apart" check directly.

The one thing I'd keep manual, or at least flag for review rather than fully automate: cases with multiple equally-good hits (the README's own example has two IAPs with 100% identical sequence) — automatic logic can detect the ambiguity, but deciding it's an acceptable "jumps a lot" edge case still benefits from a human glance. So I'd automate everything into a scored/flagged output and keep a lightweight review step only for the ambiguous tier, rather than eliminating curation entirely.



How would the files in resources/ have been generated?
Looking at the file contents rather than any docs, there are two distinct groups here:

iap.hmm.h3f/.h3i/.h3m/.h3p — these are trivial to explain: they're the binary index produced by running hmmpress resources/iap.hmm, exactly as the README says at line 72. Not hand-built, just a derived artifact of that one command.

iap.hmm — contains 4 small profiles (35 positions each, HMMER 3.4, built June 2024): IAPLTR_5F, IAPLTR_3F, IAPLTR_5R, IAPLTR_3R. That naming exactly matches the model_prime/model_end parsing logic in isa_hmmer2.py (hmmerHit.__init__, expects model_prime ∈ {"5","3"} and model_end ∈ {"R","F"}). So this file was almost certainly custom-built by the pipeline author specifically for this tool: take ~35bp windows spanning each of the 4 LTR-end/orientation combinations from a training set of real IAP LTR junctions (NSEQ=693 sequences went into the alignment), align them, and run hmmbuild per group, then concatenate the 4 resulting profiles into one file.

all_iapltr.hmm — 15 profiles (e.g. IAPLTR1_Mm, IAPEY_LTR, IAPA_MM...), each with Dfam-style accessions (DF000001774.1), RepeatMasker CC annotation blocks, per-species GA/TC/NC thresholds, and a HMMER 3.1b2 build date of Aug 2015. That format is a fingerprint of the Dfam database, not something built ad hoc — this looks like a filtered subset of Dfam's mouse HMM library (just the IAP-LTR-named entries pulled out, e.g. via hmmfetch against Dfam.hmm), not something generated by this repo's code.

The gap worth flagging: there's no script anywhere in the repo that builds either iap.hmm or all_iapltr.hmm from scratch — both are checked-in, pre-built artifacts. If reproducibility of the model itself matters for the workflow repo, that's a missing piece (the alignment/training-sequence source for the custom 35bp junction models isn't captured anywhere in code).


# Issue log (code review, 2026-10-20/21)

Issues found while reviewing the fork, grouped by pipeline step. Each entry
gives where it is, what goes wrong, the consequence, and a possible fix.
Status is one of **fixed** (changed in the working tree, not yet committed),
**open** (not changed), or **note** (behaviour to be aware of, no bug).

Evidence from real data refers to an unpublished data set
(16 samples from
13 mice, run with the Snakemake workflow; 392 sites in the audit table).

## Summary

| ID | Status | Step / file | Issue |
|----|--------|-------------|-------|
| V1 | fixed | VAF | VAF was never computed by any script |
| V2 | open | VAF / step 6 | Numerator and denominator are counted differently |
| V3 | fixed | 06_cluster_source_coverage.R | Sources wider than 10 kb silently get coverage 0 |
| V4 | fixed | 06_cluster_source_coverage.R | Source-region regex requires a `chr` prefix (fails on Ensembl names) |
| V5 | note | VAF | Equal-capture assumption breaks for non-identical/non-unique sources |
| V6 | fixed | 06_cluster_source_coverage.R | 5' edge window lies inside the LTR; all source coverages affected |
| V7 | fixed | 06_cluster_source_coverage.R | BAM pattern misses IDs with `.`/`-`; NA classification error; `try()` hides errors; hard-coded paths |
| D1 | open | BAM generation | Duplicates are never marked; `is_duplicate` checks are no-ops |
| D2 | open | isa_hmmer2.py, collect_insertions.R, 06 | UMI handling: disabled branch, two different detection rules |
| D3 | note | all counting steps | Without UMIs in read names, "UMIs" are sequence-derived 9-mers |
| D4 | note | all counting steps | 9-nt UMI space is nearly saturated |
| S1 | open | collect_insertions.R | Site ID = leftmost breakpoint; one insertion can split into several sites |
| S2 | open | collect_insertions.R | `n_mice` counts samples, not mice |
| S3 | open | collect_insertions.R | Audit `mouse` column actually holds the sample ID or `multi` |
| S4 | open | collect_insertions.R | Plots put replicate samples of one mouse on the same x position |
| S5 | note | Unpublished data | Replicate-only sites cluster in chromosome blocks (strain background?) |
| S6 | fixed | collect_insertions.R | Metadata join without `by` could silently drop/duplicate sites |
| S7 | fixed | collect_insertions.R | rds cache was reused even when tsv inputs changed |
| S8 | fixed | collect_insertions.R | Required metadata `mouse` column undocumented and unchecked |
| S9 | fixed | collect_insertions.R | Steps were not explained in comments |
| E1 | open | collect_evidence.py | Sites found in more than one sample (`multi`) are never processed |
| E2 | open | collect_evidence.py | Assumes a 6 bp target-site duplication |
| E3 | open | collect_evidence.py | Numeric sample IDs never match `--sample` |
| E4 | open | collect_evidence.py | Crashes when a site has no left-clipped reads |
| E5 | open | collect_evidence.py, README | Output format differs from the README example |
| L1 | open | extract_sequences.py, find_source_locus.py | Orphaned/unfinished scripts |
| W1 | note | Snakemake workflow | Changes here reach the workflow only via the submodule |

## VAF (zygosity) estimation

**V1. VAF was never computed — fixed**
- Where: README step 6 describes VAF = insertion support / source-locus
  coverage, but no script joins the two numbers.
- Fix: new `partridge/calculate_vaf.R`. Joins `n` (insertion table, step 3)
  with `source_coverage` (step 6) per site and sample, writes
  `vaf = n / source_coverage` with an exact CI from `stats::poisson.test`
  (ratio of two Poisson counts; works when n > source_coverage, unlike a
  binomial CI). Reproduces the README example: 6/287 = 2.1% (95% CI
  0.76–4.6%).
- Remaining: its header calls both counts "unique UMIs"; for data without
  UMIs in the read names they are sequence-derived barcodes (see D3).

**V2. Numerator and denominator are counted differently — open**
- Numerator `n` (collect_insertions.R): soft-clipped reads with an HMM LTR
  hit; unique barcodes counted per junction and then summed over the 5' and
  3' junction (one molecule can count at both ends).
- Denominator `source_coverage` (06): fully aligned reads with MAPQ > 39
  spanning ±25 bp around each outer edge of the source IAP; unique barcodes
  pooled over both edges; barcode built differently from the numerator's
  (see D2).
- Consequence: the ratio is an estimate, not a calibrated VAF; aligner
  clipping behaviour at a novel junction can lower `n`.
- Fix: count both the same way (same read requirements, same barcode
  definition, per-junction counts summed in both).

**V3. Sources wider than 10 kb get coverage 0 — fixed**
- Where: `get_source_coverage()` returns 0 when the source region is
  > 10 kb.
- Consequence: VAF becomes Inf (calculate_vaf.R now sets it to NA with a
  warning).
- Fix: `scripts/cluster_source_coverage.R` (see V6) returns NA with a
  warning; the limit is `--max-source-width` (default 10000).

**V4. Source regex requires a `chr` prefix — fixed**
- Where: 06_cluster_source_coverage.R, `^(chr\w+):(\d+)-(\d+)$`.
- Consequence: fails on Ensembl-style names (`11:7193912-...`), which the
  unpublished data set uses.
- Fix: `scripts/cluster_source_coverage.R` accepts any sequence name
  (`^([^:]+):(\d+)-(\d+)$`); tested on an Ensembl-renamed copy of
  test.bam (same result as with `chr` names).

**V6. 5' edge window lies inside the LTR — fixed**
- Where: 06_cluster_source_coverage.R, `left <- virus.gr - 25` followed by
  `end(left) <- start(left) + 50`. On a GRanges, `- 25` shrinks the range
  by 25 bp on both sides instead of shifting it, so the left window is
  start + 25 .. start + 75: entirely inside the 5' LTR. Only the right
  window (end - 25 .. end + 25) is centred on a junction as intended.
- Consequence: the source coverage counts reads inside the 5' LTR
  instead of reads spanning the 5' junction. On test_data: 445 MAPQ ≥ 40
  reads cover the old left window versus 45 spanning the 5' junction (463
  span the 3' junction). Source coverage drops from 287 to 191 unique
  barcodes when corrected, and the README example VAF changes from
  6/287 = 2.1% to 6/191 = 3.1% (95% CI 1.1–7.0%). Every source coverage
  and VAF computed with the old script is affected.
- Fix: new `scripts/cluster_source_coverage.R`, a CLI version of step 6
  with junction-centred windows (start - 25 .. start + 25). All other
  counting logic is unchanged: with the old windows it reproduces 287
  exactly. The README step 6 example still quotes 287 / 2.1%.
- Note: the 5' junction has ~10x fewer spanning reads than the 3' one on
  test_data, so the pooled coverage is dominated by the 3' junction (see
  also V2).

**V7. Other step 6 problems — fixed in cluster_source_coverage.R**
- BAMs are found with `^\w+\.bam$`; `\w` does not match `.` or `-`, so
  sample IDs such as `10.3C` (unpublished data set) are never found. New script:
  `<Expt.ID>.bam` via `--bam-dir` or `--bam`.
- `if (!d$classification[i])` errors on an empty classification cell. New
  script: empty counts as not validated.
- `try()` turns any error (missing BAM, samtools failure, malformed
  source) into a silent NA. New script: stops with a clear message.
- A region without reads errors (→ NA via `try()`); new script: 0.
- Hard-coded `test_data/` paths and `sources` list. New script: all paths
  are arguments, sources come from the audit table; `--source-table-xlsx`
  replaces `source.coverage.xlsx` (every validated source in every sample).
- UMI detection by read-name length ≥ 46 replaced by a `:<9 nt>` suffix
  (see D2).

**V5. Equal-capture assumption — note**
- The method assumes the novel copy and its source are captured equally
  because they are sequence-identical. This breaks when the novel copy
  differs from the annotated source, e.g. when the source was not unique
  and one of several hits was picked.

## Duplicates and UMIs

**D1. Duplicates are never marked — open**
- Where: `isa_hmmer2.py:641` and `extract_sequences.py:35` skip
  `is_duplicate` reads, but no step sets that flag: the README (step 1) and
  `scripts/make_bams.sh` have no markdup/Picard/umi_tools/fgbio step, and
  `make_bams.sh` does not even sort. `test_data/test.bam`'s `@PG` chain
  (bwa-mem2 → view → sort → region extract) confirms 0 duplicates flagged.
- Consequence: the checks never skip anything; deduplication relies
  entirely on barcode counting in the R scripts.
- Fix: after alignment, `samtools sort -n` → `fixmate -m` → `sort` →
  `samtools markdup --barcode-name` (takes the UMI from the last `:` field
  of the read name; samtools ≥ 1.15), or `umi_tools dedup
  --umi-separator=":"`.

**D2. Inconsistent UMI handling between scripts — open**
- `isa_hmmer2.py` `extract_barcode()`: the read-name UMI branch is disabled
  (`if False and ...`); it always writes the first 9 read bases
  (reverse-complemented for reverse reads).
- `collect_insertions.R` / `03_collect_insertions.Rmd`: use the last 9
  characters of the read name if it ends in A/C/G/T.
- `06_cluster_source_coverage.R`: uses the last 9 characters if the read
  name is ≥ 46 characters long; otherwise builds a pair-level barcode from
  4–5 bases at each mate's fragment end.
- Consequence: two different detection rules (last character vs name
  length) that can disagree for other instruments' read names; different
  fallback barcodes in numerator and denominator.
- Fix: one shared rule, e.g. regex `:([ACGTN]{9})$` on the read name, UMI
  length as a parameter, same fallback everywhere. UMIs ending in N
  currently fall back to the sequence barcode (negligible: ~0.04% of UMIs
  contain an N).

**D3. Data without UMIs in read names — note**
- `test_data/test.bam` read names have no UMI
  (`A00489:2053:HMC5KDRX3:1:2260:29188:34131`), so all "UMI" counts there
  are sequence-derived 9-mers. Different molecules sharing start bases are
  merged (undercounting, most at deep loci such as the source), so VAF is
  likely biased upward.
- The FASTQs of the unpublished data set do carry the UMI as an 8th `:` field
  (`...:1074:1096:TCCACATCA`), identical in R1 and R2, so the real UMI is
  used there (verified on a UMI-annotated copy of the test tsv: n = 7 =
  distinct read pairs, versus 6 with sequence barcodes).
- Requirement: read names must keep the UMI through trimming and alignment
  (do not use `bwa-mem2 -C`).

**D4. UMI space nearly saturated — note**
- 9 nt = 262,144 possible UMIs; 1M reads of sample 10.3C already contain
  209,237 distinct ones. UMIs only distinguish molecules in combination
  with position. The R scripts collapse within a junction/window, which is
  correct, but at very deep loci unrelated molecules will occasionally
  share a UMI and be merged.

## Site calling (collect_insertions.R, step 3)

**S1. One insertion can be split into several sites — open**
- Where: site ID `name = seqname:first_bp`, with `first_bp =
  min(breakpoint)` of the group.
- Consequence: a single stray read shifts the ID by 1–3 bp (junction
  microhomology, `bp.delta` −1 to −3), so the same insertion gets different
  names in different samples and is not counted as shared.
- Unpublished data set: 2 loci, 6 names. 11:7193912/913/914/915 is one insertion in 9
  samples (in 12.2D, 112 reads support 7193919 but one read at 7193912 sets
  the name); 12:105389037/039 is one insertion in both samples of mouse
  10.5A. 5 of the 51 "somatic" names are part of a shared site.
- Fix: use the breakpoint with most molecules per junction as the site
  coordinate, and/or merge names across samples within a few bp on the
  same strand.

**S2. `n_mice` counts samples, not mice — open**
- Where: `n_mice = length(unique(Expt.ID))`; the audit table's
  `nmice`/`multi` label is computed the same way.
- Consequence: a site found in two samples of one mouse is called
  germline. Unpublished data set (10.5A, 13.1B, 17.1B have `_1`/`_2` samples): 70 sites
  have `n_mice = 2` but occur in one mouse; single-mouse sites are 121 by
  mouse, 51 as reported.
- Fix: count distinct metadata `mouse` values for `n_mice`, add an
  `n_samples` column; base the somatic/germline split and `multi` on mice.

**S3. Audit `mouse` column holds the sample ID — open**
- The audit table's `mouse` is the `Expt.ID` of the sample, or `multi`;
  the metadata's `mouse` column is not used. All per-sample downstream
  steps (collect_evidence.py, 06, calculate_vaf.R) rely on it being the
  `Expt.ID`.
- Fix: rename to `sample`; replace `multi` by the list of samples (or one
  row per site and sample) so downstream steps can process shared sites
  (see E1). Requires updating collect_evidence.py, 06 and calculate_vaf.R
  together.

**S4. Plots overlap replicate samples — open**
- The plots use `x = mouse` (metadata), so both samples of one mouse share
  a column and their points are drawn on top of each other.
- Fix: `x = Expt.ID` and facet or label by mouse.

**S5. Replicate-only sites cluster in chromosome blocks — note**
- The 70 sites from S2 are not scattered: ~32 sites of mouse 10.5A lie on
  chr12 between 10 and 104 Mb; 13.1B has blocks on chr8/9/11; 17.1B on
  chr1/2/16. This pattern suggests inherited segments from a different
  strain background (non-reference IAPs), not somatic insertions. Check
  them with `partridge/check_strain_insertion.py` before calling them
  somatic.

**S6. Metadata join without `by` — fixed**
- Was: `inner_join(edf)` joined on every shared column name. A metadata
  column named `name`, `score`, `n`, ... silently removed most rows;
  samples missing from the metadata were silently dropped (and `n_mice`
  then disagreed with the audit table); duplicated `Expt.ID` rows
  duplicated sites; numeric IDs failed with a type error.
- Fix: joins use `by = "Expt.ID"`; the script stops with a clear error for
  a missing `Expt.ID`/`mouse` column, empty or duplicated `Expt.ID`,
  samples with sites but no metadata row, and metadata columns clashing
  with the site table. `Expt.ID` is read as text with whitespace trimmed.
  Behaviour change: samples missing from the metadata now stop the run
  instead of being dropped; leave their tsv files out instead.

**S7. Stale rds cache — fixed**
- Was: an existing `--cache-rds` was always loaded, so added, removed or
  regenerated tsv files were silently ignored.
- Fix: the cache stores a fingerprint (path, size, mtime) of its input tsv
  files and is rebuilt when they differ. Old-format caches are rebuilt once.
  Not detected: edits to `novel_sites()` itself (delete the cache then).

**S8. `mouse` column requirement — fixed**
- `--help` now documents the required `Expt.ID` and `mouse` columns; the
  script stops if either is missing.

**S9. Comments — fixed**
- Added comments explaining each step: input columns, UMI replacement,
  molecule counting, 150 bp chaining, site filter (`nprimes`, `ndir`,
  `max_mapq`), meaning of `n`/`n_mice`, and the outputs.

## Evidence collection (collect_evidence.py, step 4)

**E1. `multi` sites are never processed — open**
- Where: `d[d["mouse"] == SAMPLE]` (line 79); no sample is called `multi`.
- Consequence: sites found in more than one sample, including the 70
  single-mouse replicate sites in the unpublished data set, never get an evidence
  file and cannot be validated as README step 5 requires.
- Fix: together with S3, select rows whose sample list contains `SAMPLE`.

**E2. Hard-coded 6 bp TSD — open**
- Where: `Breakpoint(seqname, pos, pos + 6, strand)` and
  `af.fetch(seqname, pos - 1, pos + 7)`.
- Consequence: for sites with a TSD longer than 6 bp, reads at the second
  junction may be missed. The real `tsd` is computed in
  collect_insertions.R but not passed on. Impact not yet checked.
- Fix: write both junction coordinates (or `tsd`) to the audit table and
  use them here.

**E3. Numeric sample IDs never match — open**
- `pd.read_excel` reads an audit `mouse` column with numeric IDs (e.g.
  `76`) and `multi` as mixed types, while `--sample` is a string, so
  nothing matches and an empty evidence file is written silently. Not an
  issue for text IDs such as `10.3C`.
- Fix: read the column as string (`dtype={"mouse": str}`) and stop when no
  rows match.

**E4. Crash when a site has no left-clipped reads — open**
- Where: output loop, `rmaxlen = max(len(seq) for seq in bp.left_clip)`.
- Consequence: `max()` of an empty sequence raises `ValueError`. This
  happens while writing, after the whole BAM has been read, so the sample
  fails and the output file is left incomplete. A site supported only by
  right-clipped reads in this sample (or with no clipped reads in the
  6 bp window, see E2) is enough to trigger it.
- Fix: `max(..., default=0)`, or skip the padding when the list is empty.

**E5. Output format differs from the README example — open**
- The README (step 5) shows `LEFT_CLIP` lines as plain sequences, but the
  script writes each line as `>` followed by left-padding spaces, so that
  all left clips end in the same column (aligned at the junction; see
  `test_data/test.fa.gz`). The file is therefore not valid FASTA, and
  anything parsing it must strip the leading `>` and spaces.
- Fix: document the format in the README (now described in the
  collect_evidence.py docstring), or switch to a standard format (e.g.
  FASTA with one record per read and the section in the header) if the
  file is to be parsed by other tools.

## Legacy code

**L1. extract_sequences.py and find_source_locus.py — open**
- They read `evidence.reads.txt.gz` / `somatic.insertions.txt.gz`, which no
  script in the repo produces; `extract_sequences.py` requires integer
  sample IDs; `find_source_locus.py` calls `exit(0)` halfway, and the code
  after it calls `.append()` on a `set` (would crash).
- Fix: remove, or move to an `experimental/` folder with a note.

## Snakemake workflow

**W1. Changes reach the workflow via the submodule — note**
- The workflow (`snakemake_workflows/partridge-workflow`) includes this
  fork as a submodule at `workflow/scripts/PARTRIDGE`. Changes arrive only
  after commit + push here and `git submodule update --remote` + commit
  there. Deployed analysis directories keep their own snapshot (unpublished data set:
  6 Jul version; its site-calling logic is identical to the current one).
- The workflow calls only `isa_hmmer2.py` and `collect_insertions.R`, and
  passes file paths, so output-column changes (S2, S3) do not break it;
  CLI or output-file changes need matching edits in
  `workflow/rules/partridge.smk`.

## Suggested order

1. S2 + S3 + E1 together (mouse-level `n_mice`, sample list in the audit
   table, collect_evidence/06/calculate_vaf updated): changes 70 site labels
   in the unpublished data set and makes shared sites reviewable.
2. S1 (stable site ID).
3. E4 (one-line fix for a crash), E2, E3, E5. (V3, V4, V6 and V7 are fixed
   in the new scripts/cluster_source_coverage.R; update the README step 6
   example, which still quotes 287 / 2.1%, and point the README and the
   workflow to the new script.)
4. D1/D2 (duplicate marking, one UMI rule), then V2.
5. L1 cleanup.
