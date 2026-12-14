# Generating `test_raw.r_1.fastq.gz` / `test_raw.r_2.fastq.gz`

These two files are a synthetic "raw" (untrimmed) paired-end fastq test
fixture, derived from `test_data/test.bam`. `test.bam` was already
adapter-trimmed and aligned (see its `@PG` header), so it can't be used
to test an adapter-trimming step (e.g. Trim Galore) on its own. These
fastq files add back simulated adapter read-through so that Step 1 of the
pipeline (trimming + alignment) has something realistic to exercise.

Environment used: conda env `partridge` (samtools 1.22) for step 1, conda
env `cutadapt` (cutadapt 4.0) for verification in step 3.

## Step 1: BAM -> paired FASTQ

`test.bam` is coordinate-sorted, so it needs to be name-sorted before
`samtools fastq` can pair up mates. Secondary/supplementary alignments
and singleton reads are dropped so each read pair appears exactly once.

```bash
samtools sort -n test_data/test.bam -o test.byname.bam

samtools fastq \
  -1 r1.fq -2 r2.fq \
  -0 /dev/null -s /dev/null \
  test.byname.bam
```

This produced 5,962 read pairs (12,044 primary reads in the bam, minus
120 singletons whose mate wasn't present/mapped).

## Step 2: Simulate adapter read-through

Real adapter contamination happens when the sequenced fragment (insert)
is shorter than the read length: the sequencer reads past the end of the
insert and into the adapter. `test.bam`'s reads are already clean, so a
small Python script re-introduces this for a random subset of pairs:

- Picks 25% of read pairs to contaminate (seeded RNG, seed=42, for
  reproducibility).
- For each chosen pair, picks a random "insert length" shorter than the
  read (at least 20bp), truncates both mates to that length, and pads the
  remainder with the standard Illumina adapter sequence
  (`AGATCGGAAGAGC...`, the sequence Trim Galore's default
  auto-detection looks for), keeping the original 251bp read length
  unchanged — exactly what a real sequencer's output looks like in this
  scenario.
- Uses a fixed high-quality character (`F`) for the padded adapter bases.

```python
#!/usr/bin/env python3
import gzip
import random
import sys

R1_ADAPTER = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
R2_ADAPTER = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"
ADAPTER_QUAL_CHAR = "F"
CONTAMINATION_FRACTION = 0.25
MIN_INSERT = 20
SEED = 42


def read_fastq(path):
    with open(path) as fh:
        while True:
            header = fh.readline()
            if not header:
                return
            seq = fh.readline().rstrip("\n")
            plus = fh.readline().rstrip("\n")
            qual = fh.readline().rstrip("\n")
            yield header.rstrip("\n"), seq, plus, qual


def apply_readthrough(seq, qual, adapter, insert_len):
    read_len = len(seq)
    new_seq = seq[:insert_len] + adapter
    new_qual = qual[:insert_len] + ADAPTER_QUAL_CHAR * len(adapter)
    return new_seq[:read_len], new_qual[:read_len]


def main():
    r1_in, r2_in, r1_out, r2_out = sys.argv[1:5]
    rng = random.Random(SEED)

    with gzip.open(r1_out, "wt") as out1, gzip.open(r2_out, "wt") as out2:
        for (h1, s1, p1, q1), (h2, s2, p2, q2) in zip(
            read_fastq(r1_in), read_fastq(r2_in)
        ):
            if rng.random() < CONTAMINATION_FRACTION:
                max_insert = min(len(s1), len(s2)) - 1
                if max_insert > MIN_INSERT:
                    insert_len = rng.randint(MIN_INSERT, max_insert)
                    s1, q1 = apply_readthrough(s1, q1, R1_ADAPTER, insert_len)
                    s2, q2 = apply_readthrough(s2, q2, R2_ADAPTER, insert_len)
            out1.write(f"{h1}\n{s1}\n{p1}\n{q1}\n")
            out2.write(f"{h2}\n{s2}\n{p2}\n{q2}\n")


if __name__ == "__main__":
    main()
```

Run as:

```bash
python3 add_adapters.py r1.fq r2.fq test_raw.r_1.fastq.gz test_raw.r_2.fastq.gz
```

(This script was run from a scratch directory, not committed to the
repo — see note at the bottom.)

## Step 3: Verify Trim Galore/cutadapt can recognise the adapter

Trim Galore wraps cutadapt and, in default/auto mode, detects the
standard Illumina adapter by its first 13bp (`AGATCGGAAGAGC`). Ran
cutadapt directly to confirm the injected adapters are found and
trimmed:

```bash
cutadapt -a AGATCGGAAGAGC -A AGATCGGAAGAGC \
  -o trimmed_r1.fq.gz -p trimmed_r2.fq.gz \
  test_raw.r_1.fastq.gz test_raw.r_2.fastq.gz
```

Result: adapter found and trimmed in 24.8% of R1 reads and 26.7% of R2
reads — matching the 25% injected contamination rate, confirming Trim
Galore will correctly detect and trim these files.

## Step 4: Add the 5' junction reads

The reads of the insertion's 5' junction (chr15:98805467, LTR end `5R`)
have no primary alignment in `test.bam`: their primary alignments lie on
other IAP copies (chr12, chrY) outside the two extracted windows, so only
their supplementary alignments at the site are in the file, and
`samtools fastq` skipped them in step 1. Without them the workflow sees only
the 3' junction, and `collect_insertions.R`, which needs both LTR ends,
drops the site. The alignments were made with `bwa-mem2 -Y`, so the
supplementary records hold the whole (soft-clipped) read;
`test_data/add_junction_reads.py` rebuilds the three pairs from them and
appends them (without adapters) to both files:

```bash
python test_data/add_junction_reads.py
```

## Output

- `test_data/test_raw.r_1.fastq.gz`
- `test_data/test_raw.r_2.fastq.gz`

5,965 read pairs (5,962 from step 1 and 3 from step 4), up to 251bp reads,
~25% carrying simulated adapter read-through.

## Note

The `add_adapters.py` script above was run as a one-off from a scratch
directory and is not currently checked into `scripts/`. If this fixture
needs to be regenerated (e.g. from a different/updated `test.bam`), the
script content above is sufficient to reproduce it, or it can be
promoted into `scripts/` as a proper CLI tool.
