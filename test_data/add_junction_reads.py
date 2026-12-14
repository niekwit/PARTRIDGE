"""
Add the 5' junction read pairs of the test insertion to the test fastq files.

test_raw.r_1/2.fastq.gz were made from the primary alignments of test.bam
(test_raw_fastq_generation.md). The reads of the insertion's 5' junction
(chr15:98805467, LTR end 5R) have no primary alignment in test.bam: their
primary alignments lie on other IAP copies (chr12, chrY) outside the two
extracted windows, so only their supplementary alignments at the site were
kept, and samtools fastq skipped them. Without them the workflow sees only
the 3' junction, and collect_insertions.R, which needs both LTR ends, drops
the site.

The alignments were made with bwa-mem2 -Y, so the supplementary records
hold the whole read (soft clipped): each read is rebuilt from its record,
reverse complemented when the record is on the reverse strand, and
appended to the fastq file of its mate (read 1 or 2). Pairs already in the
files are skipped, so running this twice changes nothing.

Usage: python test_data/add_junction_reads.py
"""

import gzip
import os

import pysam

DATA = os.path.dirname(os.path.abspath(__file__))
BAM = os.path.join(DATA, "test.bam")
FASTQ = {
    1: os.path.join(DATA, "test_raw.r_1.fastq.gz"),
    2: os.path.join(DATA, "test_raw.r_2.fastq.gz"),
}
REGION = ("chr15", 98805400, 98805500)
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def read_names(path):
    """Read names (header without "@") of a gzipped fastq file."""
    with gzip.open(path, "rt") as fh:
        return {line[1:].split()[0] for i, line in enumerate(fh) if i % 4 == 0}


def main():
    # read pairs whose only records at the site are supplementary
    records = {}
    with pysam.AlignmentFile(BAM) as bam:
        for r in bam.fetch(*REGION):
            records.setdefault(r.query_name, []).append(r)
    pairs = {
        name: recs
        for name, recs in records.items()
        if all(r.is_supplementary for r in recs)
        and {r.is_read1 for r in recs} == {True, False}
    }

    present = read_names(FASTQ[1])
    new = {1: [], 2: []}
    for name in sorted(pairs):
        if name in present:
            continue
        for r in pairs[name]:
            seq = r.query_sequence
            qual = pysam.qualities_to_qualitystring(r.query_qualities)
            if r.is_reverse:
                seq, qual = seq.translate(COMPLEMENT)[::-1], qual[::-1]
            new[1 if r.is_read1 else 2].append(f"@{name}\n{seq}\n+\n{qual}\n")

    for mate, path in FASTQ.items():
        with gzip.open(path, "rt") as fh:
            content = fh.read()
        with gzip.GzipFile(path, "wb", mtime=0) as fh:
            fh.write((content + "".join(new[mate])).encode())
    print(f"{len(new[1])} read pair(s) added, {len(pairs) - len(new[1])} present")


if __name__ == "__main__":
    main()
