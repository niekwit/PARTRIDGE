"""
Build the mini reference of the workflow test (snakemake/.test).

The test reads (test_raw.r_1/2.fastq.gz) come from test.bam, which holds
the reads of two windows of mm39 (see its @PG header): the novel insertion
at chr15:98805467 and its source IAP at chr6:31776305-31781572. A whole
mouse genome cannot be indexed on a CI runner, so the test aligns to these
two regions only, with flanks:

  contig "15" = GRCm39 15:98795468-98815467 (site at contig position 10000)
  contig "6"  = GRCm39 6:31771305-31786572  (source at 5001-10268)

Contigs keep the Ensembl chromosome names of the workflow's genome, but
their coordinates start at 1, so a position on a contig is the GRCm39
position minus the offset below.

Writes, next to this script:
  test_reference.fa.gz  the two contigs (Ensembl REST API, GRCm39)
  test_rmsk.txt.gz      the UCSC mm39 RepeatMasker (rmsk) rows of the two
                        regions in rmsk.txt format, shifted to contig
                        coordinates and clipped to the contigs

Usage: python test_data/make_test_reference.py
"""

import gzip
import json
import os
import urllib.request

# contig name -> (UCSC chromosome, 1-based first base, 1-based last base)
REGIONS = {
    "15": ("chr15", 98795468, 98815467),
    "6": ("chr6", 31771305, 31786572),
}
ENSEMBL = (
    "https://rest.ensembl.org/sequence/region/mouse/{chrom}:{start}..{end}:1"
    "?content-type=application/json;coord_system_version=GRCm39"
)
UCSC = (
    "https://api.genome.ucsc.edu/getData/track?genome=mm39;track=rmsk;"
    "chrom={chrom};start={start};end={end}"
)
RMSK_COLUMNS = [
    "bin",
    "swScore",
    "milliDiv",
    "milliDel",
    "milliIns",
    "genoName",
    "genoStart",
    "genoEnd",
    "genoLeft",
    "strand",
    "repName",
    "repClass",
    "repFamily",
    "repStart",
    "repEnd",
    "repLeft",
    "id",
]
OUTDIR = os.path.dirname(os.path.abspath(__file__))


def get_json(url):
    """Fetch a URL and parse its JSON body."""
    req = urllib.request.Request(url, headers={"User-Agent": "generic-client"})
    with urllib.request.urlopen(req) as resp:
        return json.load(resp)


def main():
    fasta, rmsk = [], []
    for contig, (ucsc_chrom, start, end) in REGIONS.items():
        seq = get_json(ENSEMBL.format(chrom=contig, start=start, end=end))["seq"]
        assert len(seq) == end - start + 1, (contig, len(seq))
        fasta.append(f">{contig}\n")
        fasta.extend(seq[i : i + 60] + "\n" for i in range(0, len(seq), 60))

        # rmsk coordinates are 0-based, half-open; the contig starts at the
        # 0-based position start - 1
        offset = start - 1
        data = get_json(UCSC.format(chrom=ucsc_chrom, start=offset, end=end))
        rows = data["rmsk"]
        rows = rows if isinstance(rows, list) else rows[ucsc_chrom]
        for r in sorted(rows, key=lambda r: r["genoStart"]):
            s = max(r["genoStart"], offset) - offset
            e = min(r["genoEnd"], end) - offset
            if e <= s:
                continue
            r = dict(r, genoStart=s, genoEnd=e, genoLeft=-(len(seq) - e))
            rmsk.append("\t".join(str(r[c]) for c in RMSK_COLUMNS) + "\n")

    # mtime=0: the same content gives the same bytes
    with gzip.GzipFile(
        os.path.join(OUTDIR, "test_reference.fa.gz"), "wb", mtime=0
    ) as fh:
        fh.write("".join(fasta).encode())
    with gzip.GzipFile(os.path.join(OUTDIR, "test_rmsk.txt.gz"), "wb", mtime=0) as fh:
        fh.write("".join(rmsk).encode())
    print(f"{len(REGIONS)} contigs, {len(rmsk)} RepeatMasker rows -> {OUTDIR}")


if __name__ == "__main__":
    main()
