# Tutorial with the test data

The repository contains a small test data set, `test_data/test.bam`, with one novel insertion.
Each step takes about a second on a laptop. Run the commands from the repository root with the
[standalone environment](installation.md#standalone-scripts) activated.

## Step 2: Extract insertions

```bash
python partridge/isa_hmmer2.py --bam test_data/test.bam --outdir test_data --threads 1
```

This writes `test_data/test.isa.tsv`, the reads with evidence of an IAP insertion.

## Step 3: Collect insertions

Run `scripts/03_collect_insertions.Rmd` in RStudio, or
[`collect_insertions.R`](reference/generated/collect_insertions.md) with a metadata table that
lists the sample `test`. This writes `isa.audit.xlsx` and `isa_hmmer2_out.xlsx` in `test_data/`.

## Step 4: Collect the evidence

```bash
python partridge/collect_evidence.py --audit-xlsx test_data/isa.audit.xlsx \
  --bam test_data/test.bam --sample test --output test_data/test.fa.gz
```

## Step 5: Validate the insertion

The test data has one candidate, `chr15:98805467-98805473`. View the evidence with
`zcat test_data/test.fa.gz` and go through the [rules](analysis/validation.md):

1. **LTR coverage on both ends.** The right-clipped sequence is 158 bp
   (`TGTTATTCGACGCGTTCTCACGACC...`) and the left-clipped sequence 145 bp
   (`...GACGGCGAATGTGGGGGCGGCTCCCAAC`).
2. **Not in a repetitive region.** In the
   [UCSC genome browser](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39) the site is in an exon of
   *Lmbr1*, not in a repeat.
3. **Concordant LTR starts.** All reads start the LTR at the same position.
4. **TSD.** 6 bp, `AGGAGG` (the distance between the two coordinates of the site).
5. **Source LTR pair.** BLAT of the right clip followed by the left clip gives 99% identical hits
   at chr6:31776305-31776668 and chr6:31781207-31781570, both LTRs of an IAPEz just downstream of
   *Gm43156*.

The same checks run automatically with the mm39 genome and its RepeatMasker annotation:

```bash
python partridge/flag_novel_insertions.py --audit-xlsx test_data/isa.audit.xlsx \
  --bam test_data/test.bam --sample test \
  --genome mm39.fa --blat-db mm39.2bit --rmsk rmsk.txt.gz \
  --output test_data/isa.audit.flagged.xlsx
```

The site passes all five rules, with source `chr6:31776305-31781572`. The TSD is reported as 7 bp,
`AGGAGGC`: one base at the LTR terminus matches the genome and is counted as part of the TSD.

Open `test_data/isa.audit.xlsx`, add a `classification` column with TRUE for this site and a
`source` column with `chr6:31776305-31781572`.

## Step 6: Source coverage and allele frequency

```bash
Rscript scripts/cluster_source_coverage.R --bam test_data/test.bam \
  --audit-xlsx test_data/isa.audit.xlsx \
  --output-xlsx test_data/isa.audit.source_coverage.xlsx
Rscript partridge/calculate_vaf.R --insertions test_data/isa_hmmer2_out.xlsx \
  --source-coverage test_data/isa.audit.source_coverage.xlsx --output test_data/isa.vaf.xlsx
```

The source coverage is 191 molecules and the insertion has 6, so the estimated allele frequency is
6/191 = 3.1% (95% CI 1.1-7.0%).
