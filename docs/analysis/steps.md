# Analysis steps

The analysis runs in six steps. Steps 1-4 and a pre-screen of step 5 are also part of the
[Snakemake workflow](../workflow/overview.md).

1. [Generate BAM files](#step-1-generate-bam-files)
2. [Extract insertions](#step-2-extract-insertions)
3. [Collect insertions](#step-3-collect-insertions)
4. [Gather evidence sequences](#step-4-gather-evidence-sequences)
5. [Validate novel insertion sites](#step-5-validate-novel-insertion-sites)
6. [Measure source virus coverage](#step-6-measure-source-virus-coverage)

## Step 1: Generate BAM files

- Trim the sequencing adapters, for example with
  [Trimmomatic](http://www.usadellab.org/cms/index.php?page=trimmomatic) or Trim Galore.
- Align to the [GRCm39](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001635.27/) reference
  genome with [bwa-mem2](https://github.com/bwa-mem2/bwa-mem2).
- Sort by coordinate and index the BAM files with samtools.

[`scripts/make_bams.sh`](https://github.com/niekwit/PARTRIDGE/blob/main/scripts/make_bams.sh) is
an example.

:::{tip}
Align with `bwa-mem2 mem -Y` (soft clipping for supplementary alignments). Most reads that span an
insertion junction are supplementary alignments; with the default hard clipping their clipped LTR
sequence is lost.
:::

## Step 2: Extract insertions

[`isa_hmmer2.py`](../reference/generated/isa_hmmer2.md) searches the soft-clipped part of every
read for an IAP LTR end with HMMER and writes one row per read that spans a genome-LTR junction.

```bash
python partridge/isa_hmmer2.py --bam sample.bam --outdir breakpoints --threads 6
```

| Option | Description |
|---|---|
| `--bam` | Aligned, coordinate-sorted BAM of one sample |
| `--outdir` | Output directory, created if needed. The output is `<bam basename>.isa.tsv`; the name is fixed so the next steps can find it |
| `--threads` | Number of threads; 6 gives the best performance |
| `--hmm` | IAP HMM, default `resources/iap.hmm` (pressed with `hmmpress`) |
| `--chunksize` | Records per multiprocessing chunk, default 100 |

## Step 3: Collect insertions

[`collect_insertions.R`](../reference/generated/collect_insertions.md) combines the `.isa.tsv`
files of all samples into insertion sites:

1. Per sample, reads are collapsed to unique molecules (UMIs) per junction, nearby junctions are
   clustered, and clusters with evidence for both ends of one inserted element are kept. The
   site coordinate (`first_bp`) is the leftmost of the two dominant junctions.
2. Sites in different samples within `--merge-distance` bp (default 5) on the same strand are
   merged into one site.
3. Each site is classified by the number of animals it is found in (`n_mice`): one animal
   (candidate somatic insertion) or more (inherited).

```bash
Rscript scripts/collect_insertions.R \
  --tsv-dir breakpoints \
  --metadata metadata.xlsx \
  --somatic-pdf somatic.pdf --germline-pdf germline.pdf \
  --output-xlsx isa_hmmer2_out.xlsx --audit-xlsx isa.audit.xlsx
```

The metadata table needs an `Expt.ID` column (the `.isa.tsv` file name without the extension) and
a `mouse` column. The outputs are:

- `isa_hmmer2_out.xlsx`: one row per site and sample, with the read support;
- `isa.audit.xlsx`: one row per site, for validation. Its `mouse` column holds the sample a site
  was found in, or `multi` for sites in several samples.

The original interactive version of this step is
[`scripts/03_collect_insertions.Rmd`](https://github.com/niekwit/PARTRIDGE/blob/main/scripts/03_collect_insertions.Rmd).

## Step 4: Gather evidence sequences

[`collect_evidence.py`](../reference/generated/collect_evidence.md) writes, for every candidate
somatic site of a sample, the clipped sequences on both sides and the mates of the clipped reads:

```bash
python partridge/collect_evidence.py --audit-xlsx isa.audit.xlsx \
  --bam sample.bam --sample sampleA --output sampleA.evidence.fa.gz
```

The output is a FASTA-like text file, one block per site:

```text
@chr16:93993165-93993171 (-)
>RIGHT_CLIP
TGTTATTCGACGCGTTCTCACGACCGGCCAGGAA
TGTTATTCGACGCGTTCTCACGACCGGCCAGGAAGAACACCACAGACC
>LEFT_CLIP
GGCTCATGCGCAGATTATTTGTTTACCAACTTAGAACACAGGATGTCAGCGCC...
>LEFT_MATE
CTGTGTTACGGGAACCTTATAACCTTGATTCGCAGTTCTGGTTCTGGAATGAGG...
>RIGHT_MATE
```

- The header gives the site (TSD start to end) and the strand.
- `>RIGHT_CLIP` lists the sequences clipped to the right of the junction (in + strand direction),
  `>LEFT_CLIP` those clipped to the left. These are the LTR ends of the inserted element.
- `>LEFT_MATE` and `>RIGHT_MATE` hold the full sequences of the mates, which lie inside the
  inserted element. They help when the clipped sequences alone do not identify the source.

```{image} ../_images/collect_evidence_algorithm.svg
:alt: How collect_evidence.py selects clipped reads and mates
```

## Step 5: Validate novel insertion sites

Each candidate is checked against five rules; see [Validation rules](validation.md). The checks
can be pre-screened with `flag_novel_insertions.py`, but the final decision is manual.

## Step 6: Measure source virus coverage

The variant allele frequency (VAF) of an insertion is estimated from the coverage of its source
IAP. The source copy is fixed in the genome (homozygous in inbred strains) and is captured as
efficiently as the sequence-identical new copy, so the ratio of their coverages estimates the
fraction of alleles that carry the insertion.

Only manually validated insertions are used. Add two columns to `isa.audit.xlsx`:
`classification` (TRUE for a validated insertion) and `source` (the source element, for example
`chr6:31776305-31781572`). If the source is not unique, give one of the candidates: see
[Source element](validation.md#source-element-rule-5) for how the candidates are found and
ranked.

```bash
Rscript scripts/cluster_source_coverage.R --bam sample.bam --audit-xlsx isa.audit.xlsx \
  --output-xlsx isa.audit.source_coverage.xlsx
Rscript partridge/calculate_vaf.R --insertions isa_hmmer2_out.xlsx \
  --source-coverage isa.audit.source_coverage.xlsx --output isa.vaf.xlsx
```

[`cluster_source_coverage.R`](../reference/generated/cluster_source_coverage.md) counts the unique
molecules spanning the edges of each source element;
[`calculate_vaf.R`](../reference/generated/calculate_vaf.md) divides the insertion support by it
and gives an exact 95% confidence interval (`stats::poisson.test`). It also marks the carriers of
inherited sites, discounting samples with only index-hopped reads (`--carrier-fraction`), and
whether the source is identical to the insertion (`--identical-min`); a VAF from a non-identical
source can be too low. See [Allele frequencies](../workflow/output.md#allele-frequencies).

The workflow runs this step itself, see [Allele frequencies](../workflow/output.md#allele-frequencies).
With `--classification-column possible_novel_insertion`, `cluster_source_coverage.R` takes the
sites and sources straight from `flagged_insertions.xlsx`; `--include-multi` adds the inherited
sites as a germline control.

:::{note}
`cluster_source_coverage.R` replaces the original `scripts/06_cluster_source_coverage.R`, whose
window at the 5' edge of the source lies entirely inside the 5' LTR. On the test data the
original reports a source coverage of 287 instead of 187 (it also made each read one base longer
than its alignment, which counts reads that end one base short of a window).
:::
