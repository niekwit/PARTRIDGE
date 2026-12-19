"""
Automate the step-5 checks (README rules 1-5) for every candidate insertion
site in the audit table from collect_insertions.R (step 3), and flag sites
that pass all of them as possible novel insertions.

No site is removed: every row of the audit table is written back out, with
one set of columns per rule and a final "possible_novel_insertion" flag.
The flag is a pre-screen to prioritise manual validation, not a replacement
for it; the "classification" column used by cluster_source_coverage.R is
left for you to fill in (the workflow uses possible_novel_insertion and the
rule-5 "source" for its VAF, with --classification-column).

Input
-----
--audit-xlsx  audit table from collect_insertions.R ("name" = seqname:first_bp,
              "seqname", "strand", "first_bp", "mouse").
--bam/--sample  one or more coordinate-sorted, indexed BAMs with the Expt.ID
              of each (same order). Rows whose "mouse" matches none of the
              samples (e.g. "multi") are kept but not evaluated, unless
              --multi-sources is given.
--multi-sources  also evaluate the "multi" rows (sites found in several
              samples), on the clips of all BAMs pooled, mainly to find their
              source element: inherited insertions are germline (VAF about
              0.5 or 1) and serve as a positive control for the VAF
              (calculate_vaf.R). They get the rule columns but are never
              flagged as possible novel insertions.
--genome      indexed reference FASTA (samtools faidx), used for the TSD
              sequence and, unless --blat-db is given, as the BLAT database.
--rmsk        optional RepeatMasker annotation, either UCSC rmsk.txt(.gz) or
              a BED file (name in column 4). Without it rule 2 is not
              evaluated.

Method, per site
----------------
Clipped reads are taken from the BAM rather than from the collect_evidence.py
evidence file, because the TSD (rule 4) needs the junction coordinates, which
that file does not keep. All mapped, non-secondary, non-QC-fail records are
used, including supplementary alignments (in practice most junction-spanning
reads are supplementary). A soft clip on either end of a read counts when it
is at least --min-clip-len bp long and its junction lies within --window bp of
first_bp:
  - right clip: junction = last aligned base (1-based), clip = bases after it;
  - left clip: junction = first aligned base (1-based), clip = bases before it.
For each side the most frequent junction is the breakpoint, and a majority-
vote consensus of the clips at that breakpoint, anchored at the junction, is
the LTR-end sequence. As in collect_evidence.py, all sequences are on the
reference forward strand.

Rule 1  LTR coverage: at least one concordant clip longer than
        --min-ltr-len (20) bp on both the right and the left side.
Rule 2  Not in a repeat: no RepeatMasker element whose name, class or family
        matches --repeat-pattern (default "IAP|ERVK": IAPs and the rest of
        their ERVK family) overlaps the TSD extended by --repeat-flank bp on
        each side. Insertions into other repeats (LINEs, SINEs, ERVL-MaLRs,
        DNA transposons) are common among validated insertions and pass;
        "--repeat-pattern ." makes any repeat fail. All overlapping repeats
        are listed in "overlapping_repeats" so you can judge whether they are
        "obviously repetitive", the ones that fail the rule in
        "blocking_repeats". NA without --rmsk.
Rule 3  Concordant LTR start: the clips near the site start the LTR at the
        same place. A clip whose junction is d bp from the breakpoint (the
        aligner clipped or extended a few bases) is concordant if |d| <=
        --max-shift and, after correcting for d, its first bases next to the
        junction match the consensus (<= 10% mismatches over up to 20 bp).
        Both sides need clips, and at most --max-discordant-frac (10%) of
        all clips may be discordant. With hundreds to thousands of clips per
        site, a few discordant ones are alignment noise (0.1-1% at most
        sites), so requiring none fails nearly every deep site; published
        validated sites have up to 8.6%. "--max-discordant-frac 0" restores
        the strict "no discordant clip" rule.
Rule 4  TSD: the right breakpoint lies inside or past the left one, so the
        duplicated stretch [left breakpoint, right breakpoint] is between
        --min-tsd and --max-tsd bp (defaults: more than 2, less than 30).
        Note: a base at the LTR terminus that happens to match the genome is
        absorbed into the alignment, so the TSD can be 1-2 bp longer than
        the "true" one (the test site gives 7 bp, AGGAGGC, where the README
        counts the 6 bp AGGAGG).
Rule 5  Source LTR pair: the right-clip consensus followed directly by the
        left-clip consensus (the query pasted into UCSC BLAT in the manual
        protocol), each cut to its --max-query-side (150) bp next to the
        junction, is aligned to the genome with BLAT. The cut keeps the two
        halves from overlapping inside one LTR (~350 bp for IAPs): with long
        reads they otherwise do, the query becomes longer than the LTR it
        matches and the identity is penalised for the size difference, so
        the true source can fall below the threshold. Hits with identity >
        --min-identity (93%, computed as on the UCSC BLAT web page via
        pslCalcMilliBad) that cover >= --min-query-cov of the query and
        span at most --max-hit-span (1000) bp of genome qualify; the span
        limit removes gapped alignments over hundreds of kb, which are not
        LTRs. Hits scoring within --score-tolerance (1%) of the best
        qualifying hit are the best hits, so near-equal sources are not
        decided by a point of score. Each best hit with another qualifying
        hit on the same chromosome and strand starting --pair-min to
        --pair-max bp (2-8 kb) away is a candidate source: both LTRs of one
        full-length element. Candidates are ranked by the summed score of
        their two LTR hits; "source" is the first (span of both LTRs,
        1-based), "source_candidates" lists all, "source_unique" says
        whether there is exactly one. Candidates with equal scores are
        ordered by chromosome name (as text) and position, which says
        nothing about which is the source: "source_score" is the summed
        score of the source, "source_candidate_scores" those of the listed
        candidates, and "n_tied_candidates" the number of candidates
        (source included) with the source's score; with more than one, the
        source is an arbitrary pick among equals. "source_identity" is the lower BLAT
        identity of the source's two LTR hits ("source_ltr_identities" gives
        both); "best_hit_identity" belongs to the best single hit, which can
        be another element, such as a solo LTR. Rule 5 is required: the source is
        needed to design primers that confirm the insertion. With several
        candidates, check them all before designing primers.
        BLAT edges can lie a few bp inside the element (LTR bases matching
        the genome at the insertion site are missing from the query; on the
        test data the end is 31781570 instead of 31781572). With --rmsk, each
        outer edge is moved to the edge of a RepeatMasker record within
        --snap-max bp; "source_edges" says whether the edges come from
        RepeatMasker ("rmsk") or BLAT. Exact edges matter for step 6, whose
        junction windows are centred on them.

Rule 6  Not on a strain segment (does not change the flag, see below): with
        --cluster-tests (cluster_tests.tsv from strain_segments.py), a site
        lies on a strain segment when its sample has a cluster of single-
        mouse sites on the same chromosome whose span includes the site, and
        the cluster's SNP test has q <= --max-cluster-q (0.05) with either
          - odds ratio >= --min-cluster-odds (2): a clear SNP block, or
          - a site density in the span at least --min-density-fold (10)
            times the sample's genome-wide density, with density q <=
            --max-cluster-q: densely clustered sites with a weaker SNP
            signal, as on a segment from a strain close to the reference.
        Such a sample carries a chromosome segment from a non-reference
        strain background there, so the site is probably an inherited IAP
        polymorphism of that strain rather than a somatic insertion: it can
        pass rules 1-5 because it is a real insertion. "strain_segment"
        gives the cluster span with its odds ratio, q and density fold, also
        for clusters below the thresholds; "on_strain_segment" is TRUE for sites in a
        cluster that meets them, which fail rule 6. Without --cluster-tests,
        or when the file does not exist (strain_segments.py writes it only
        when there are clusters), every site is FALSE.

possible_novel_insertion is TRUE when every evaluated rule of 1-5 passes;
"failed_rules" and "rules_not_evaluated" say why it is not. Rule 6 is
applied per output instead (e.g. the workflow's circos plot), because the
VAF of the sites that fail it is the evidence that they are inherited: filter
on "on_strain_segment" as well to count somatic sites.

Output
------
The audit table with extra columns, written as .xlsx or tab-separated text
depending on the --output extension. An .xlsx file has the table on sheet
"insertions" and, on sheet "rules", an explanation of each rule with the
parameter values used in the run, their defaults and whether they changed.

Dependencies beyond this repo's usual environment: the BLAT binary
(bioconda::blat) on PATH or given with --blat. Standalone BLAT without an
.ooc file is used on purpose: an .ooc file masks over-represented 11-mers,
which include IAP LTR sequence.
"""

import argparse
import gzip
import logging
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
from collections import Counter
from dataclasses import dataclass, field

import pandas as pd
from openpyxl.styles import Alignment
import pysam

logger = logging.getLogger("flag_novel_insertions")

PSL_COLUMNS = [
    "matches",
    "misMatches",
    "repMatches",
    "nCount",
    "qNumInsert",
    "qBaseInsert",
    "tNumInsert",
    "tBaseInsert",
    "strand",
    "qName",
    "qSize",
    "qStart",
    "qEnd",
    "tName",
    "tSize",
    "tStart",
    "tEnd",
    "blockCount",
    "blockSizes",
    "qStarts",
    "tStarts",
]


@dataclass
class Clip:
    """
    One soft-clipped read end at a candidate insertion site.

    Attributes
    ----------
    junction : int
        1-based reference position of the last aligned base before the clip
        (right clips) or the first aligned base after it (left clips).
    seq : str
        The clipped bases on the reference forward strand, oriented so that
        seq[0] is the base next to the junction (left clips are reversed).
    """

    junction: int  # 1-based reference position of the aligned base at the junction
    seq: str  # clipped bases, oriented so that seq[0] is next to the junction


@dataclass
class Side:
    """
    All clips on one side (right or left) of a site and the summary that
    evaluate_side() derives from them.

    Attributes
    ----------
    clips : list of Clip
        Clips on this side, sequences oriented junction-first.
    breakpoint : int or None
        Most frequent junction position (1-based); None without clips.
    consensus : str
        Majority-vote consensus of the clips at the breakpoint, junction-first.
    n_concordant, n_discordant : int
        Clips that do / do not start the LTR at the breakpoint (rule 3).
    max_ltr_len : int
        Longest LTR stretch (bp) covered by one concordant clip (rule 1).
    """

    clips: list = field(default_factory=list)
    breakpoint: int = None
    consensus: str = ""
    n_concordant: int = 0
    n_discordant: int = 0
    max_ltr_len: int = 0


def parse_args():
    p = argparse.ArgumentParser(
        prog="flag_novel_insertions.py",
        description=(
            "Apply the step-5 validation rules to every candidate insertion "
            "site and flag possible novel insertions (no site is removed)."
        ),
    )
    p.add_argument("--audit-xlsx", required=True, help="isa.audit.xlsx from step 3")
    p.add_argument("--bam", required=True, nargs="+", help="indexed BAM(s)")
    p.add_argument(
        "--sample",
        required=True,
        nargs="+",
        help="Expt.ID of each BAM, same order, matched to the 'mouse' column",
    )
    p.add_argument("--genome", required=True, help="faidx-indexed reference FASTA")
    p.add_argument("--output", required=True, help="output .xlsx, .tsv or .txt")
    p.add_argument("--rmsk", help="UCSC rmsk.txt(.gz) or BED of repeats (rule 2)")
    p.add_argument(
        "--blat-db",
        help="BLAT database (.2bit recommended, much faster); default: --genome",
    )
    p.add_argument("--blat", default="blat", help="BLAT binary (default: on PATH)")
    p.add_argument(
        "--blat-args",
        default="-minIdentity=90",
        help="extra BLAT arguments, one string (default: %(default)s)",
    )
    p.add_argument("--window", type=int, default=30, help="bp around first_bp")
    p.add_argument("--min-clip-len", type=int, default=5)
    p.add_argument("--min-ltr-len", type=int, default=20, help="rule 1, exclusive")
    p.add_argument("--repeat-flank", type=int, default=0, help="rule 2")
    p.add_argument(
        "--repeat-pattern",
        default="IAP|ERVK",
        help="rule 2: regex on repeat name/class/family; overlapping repeats "
        "that match fail the rule ('.' = any repeat; default: %(default)s)",
    )
    p.add_argument("--max-shift", type=int, default=5, help="rule 3")
    p.add_argument(
        "--max-discordant-frac",
        type=float,
        default=0.1,
        help="rule 3: largest fraction of discordant clips, inclusive "
        "(0: none allowed; default: %(default)s)",
    )
    p.add_argument("--min-tsd", type=int, default=3, help="rule 4, inclusive")
    p.add_argument("--max-tsd", type=int, default=29, help="rule 4, inclusive")
    p.add_argument(
        "--min-identity", type=float, default=93.0, help="rule 5, %%, exclusive"
    )
    p.add_argument("--min-query-cov", type=float, default=0.9, help="rule 5")
    p.add_argument(
        "--max-query-side",
        type=int,
        default=150,
        help="rule 5: bp of each clip consensus used in the BLAT query (0: all)",
    )
    p.add_argument(
        "--max-hit-span",
        type=int,
        default=1000,
        help="rule 5: largest genome span (bp) of a qualifying hit (0: no limit)",
    )
    p.add_argument(
        "--score-tolerance",
        type=float,
        default=0.01,
        help="rule 5: hits within this fraction of the best score are best hits",
    )
    p.add_argument("--pair-min", type=int, default=2000, help="rule 5, bp")
    p.add_argument("--pair-max", type=int, default=8000, help="rule 5, bp")
    p.add_argument(
        "--snap-max",
        type=int,
        default=20,
        help="rule 5: move source edges to RepeatMasker edges within N bp (0: off)",
    )
    p.add_argument("--max-candidates", type=int, default=20, help="listed sources")
    p.add_argument(
        "--multi-sources",
        action="store_true",
        help="also evaluate 'multi' sites on the clips of all BAMs pooled, to "
        "find their source (VAF control); they are never flagged",
    )
    p.add_argument(
        "--cluster-tests",
        help="rule 6: cluster_tests.tsv from strain_segments.py (a "
        "missing file means no clusters)",
    )
    p.add_argument(
        "--max-cluster-q",
        type=float,
        default=0.05,
        help="rule 6: largest cluster q-value (inclusive)",
    )
    p.add_argument(
        "--min-cluster-odds",
        type=float,
        default=2.0,
        help="rule 6: smallest cluster odds ratio (inclusive)",
    )
    p.add_argument(
        "--min-density-fold",
        type=float,
        default=10.0,
        help="rule 6: smallest site-density fold of a cluster with an "
        "odds ratio below --min-cluster-odds (inclusive)",
    )
    args = p.parse_args()
    if len(args.bam) != len(args.sample):
        p.error("--bam and --sample need the same number of values")
    args.defaults = {k: p.get_default(k) for k in vars(args)}
    return args


def soft_clips(read):
    """
    Soft-clip lengths at both ends of an aligned read.

    Hard clips are skipped, so a soft clip inside a hard clip (e.g. 5H10S...)
    is still found.

    Parameters
    ----------
    read : pysam.AlignedSegment
        A mapped read.

    Returns
    -------
    tuple of int
        (left, right) soft-clip lengths in bp; 0 where the end is not soft
        clipped.
    """
    ops = [(op, n) for op, n in read.cigartuples if op != pysam.CHARD_CLIP]
    left = ops[0][1] if ops[0][0] == pysam.CSOFT_CLIP else 0
    right = ops[-1][1] if ops[-1][0] == pysam.CSOFT_CLIP else 0
    return left, right


def collect_clips(bam, seqname, first_bp, window, min_clip_len):
    """
    Collect the soft clips whose junction lies near a candidate site.

    Unmapped, secondary and QC-fail records are skipped; supplementary
    alignments are kept. Each end of a read is considered separately, so a
    read clipped on both ends can contribute a clip on either side.

    Parameters
    ----------
    bam : pysam.AlignmentFile
        Indexed BAM of the sample.
    seqname : str
        Chromosome of the site.
    first_bp : int
        1-based site position from the audit table.
    window : int
        Only clips with a junction within first_bp +/- window are kept.
    min_clip_len : int
        Minimum clip length in bp.

    Returns
    -------
    tuple of Side
        (right, left): right clips (bases after the alignment end) and left
        clips (bases before the alignment start), both junction-first.
    """
    right, left = Side(), Side()
    lo, hi = first_bp - window, first_bp + window
    for r in bam.fetch(seqname, max(0, lo - 1), hi):
        if r.is_unmapped or r.is_secondary or r.is_qcfail or r.query_sequence is None:
            continue
        lclip, rclip = soft_clips(r)
        if rclip >= min_clip_len and lo <= r.reference_end <= hi:
            right.clips.append(Clip(r.reference_end, r.query_sequence[-rclip:]))
        if lclip >= min_clip_len and lo <= r.reference_start + 1 <= hi:
            # reversed so that, as for right clips, seq[0] touches the junction
            left.clips.append(
                Clip(r.reference_start + 1, r.query_sequence[:lclip][::-1])
            )
    return right, left


def majority_consensus(seqs):
    """
    Column-wise majority-vote consensus of sequences anchored at position 0.

    Each column is called from the sequences long enough to reach it, so the
    consensus is as long as the longest sequence. Ties go to the base seen
    first.

    Parameters
    ----------
    seqs : list of str
        Non-empty list of sequences aligned at their first base.

    Returns
    -------
    str
        The consensus sequence.
    """
    length = max(len(s) for s in seqs)
    cons = []
    for i in range(length):
        counts = Counter(s[i] for s in seqs if i < len(s))
        cons.append(counts.most_common(1)[0][0])
    return "".join(cons)


def junction_matches(a, b, k=20):
    """
    Test whether two junction-first sequences agree next to the junction.

    Compares the first min(len(a), len(b), k) bases position by position
    (no gaps) and allows up to 10% mismatches, at least 1.

    Parameters
    ----------
    a, b : str
        Sequences whose first base is the base next to the junction.
    k : int
        Maximum number of bases compared.

    Returns
    -------
    bool
        True if the sequences match; also True if there is nothing to
        compare (an empty sequence).
    """
    n = min(len(a), len(b), k)
    if n == 0:
        return True
    mismatches = sum(x != y for x, y in zip(a[:n], b[:n]))
    return mismatches <= max(1, int(0.1 * n))


def evaluate_side(side, first_bp, max_shift, toward_genome):
    """
    Derive the breakpoint, LTR consensus and clip concordance of one side.

    The breakpoint is the most frequent junction (ties: closest to first_bp)
    and the consensus is built from the clips at the breakpoint only. Every
    clip is then compared with the consensus after correcting for its shift
    d from the breakpoint (rule 3); concordant clips also set max_ltr_len
    (rule 1). Results are written into `side`; nothing happens without clips.

    Parameters
    ----------
    side : Side
        Clips of one side, from collect_clips(); updated in place.
    first_bp : int
        1-based site position from the audit table, to break ties.
    max_shift : int
        Largest |d| (bp) a clip may be shifted and still be concordant.
    toward_genome : int
        Sign of a junction shift that puts extra genomic bases into the
        clip: -1 for right clips (read clipped before the breakpoint), +1
        for left clips (read clipped after it).
    """
    if not side.clips:
        return
    counts = Counter(c.junction for c in side.clips)
    top = max(counts.values())
    side.breakpoint = min(
        (j for j, n in counts.items() if n == top), key=lambda j: abs(j - first_bp)
    )
    side.consensus = majority_consensus(
        [c.seq for c in side.clips if c.junction == side.breakpoint]
    )
    for c in side.clips:
        # d > 0: d genomic bases precede the LTR in the clip;
        # d < 0: the first -d LTR bases were aligned to the genome.
        d = (c.junction - side.breakpoint) * toward_genome
        if abs(d) > max_shift or len(c.seq) <= d:
            side.n_discordant += 1
            continue
        a, b = (c.seq[d:], side.consensus) if d >= 0 else (c.seq, side.consensus[-d:])
        if junction_matches(a, b):
            side.n_concordant += 1
            side.max_ltr_len = max(side.max_ltr_len, len(c.seq) - d)
        else:
            side.n_discordant += 1


def read_repeats(path, seqnames):
    """
    Load a RepeatMasker annotation for the chromosomes of interest (rule 2).

    The format is detected from the first line: UCSC rmsk.txt (>= 13
    columns, numeric "bin" first) or BED (chrom, start, end, name and, with
    8 or more columns, the repeat family in column 8 as written by the
    partridge-workflow: name, score, strand, class, family).

    Parameters
    ----------
    path : str
        UCSC rmsk.txt or BED file, optionally gzipped.
    seqnames : set of str
        Chromosomes to keep.

    Returns
    -------
    dict of str to pandas.DataFrame
        Per chromosome, a table with 0-based half-open "start"/"end", a
        "name" (repName/repClass for rmsk.txt, column 4 for BED) and a
        "family" (repFamily for rmsk.txt, column 8 for BED, else empty).
    """
    with gzip.open(path, "rt") if path.endswith(".gz") else open(path) as fh:
        first = fh.readline().rstrip("\n").split("\t")
    if len(first) >= 13 and first[0].isdigit():  # UCSC rmsk.txt
        cols = [5, 6, 7, 10, 11, 12]
        names = ["chrom", "start", "end", "name", "rclass", "family"]
    elif len(first) >= 8:  # BED with class and family
        cols, names = [0, 1, 2, 3, 7], ["chrom", "start", "end", "name", "family"]
    else:  # BED
        cols, names = [0, 1, 2, 3], ["chrom", "start", "end", "name"]
    rep = pd.read_csv(
        path,
        sep="\t",
        header=None,
        usecols=cols,
        names=names,
        comment="#",
        dtype={"chrom": str},
    )
    rep = rep[rep["chrom"].isin(seqnames)]
    if "rclass" in rep:
        rep["name"] = rep["name"] + "/" + rep["rclass"]
    if "family" not in rep:
        rep["family"] = ""
    rep["family"] = rep["family"].fillna("").astype(str)
    return {c: g for c, g in rep.groupby("chrom")}


def psl_milli_bad(h):
    """
    Per-mille "badness" of a PSL hit, as pslCalcMilliBad(psl, isMrna=TRUE) in
    the UCSC kent source.

    The UCSC BLAT web page reports identity as 100 - milliBad * 0.1; this
    reproduces it so the threshold in rule 5 means the same as in the manual
    protocol. Mismatches, query inserts and a log penalty for the query/target
    size difference count as bad; target inserts (introns) do not.

    Parameters
    ----------
    h : pandas.Series
        One PSL row (columns as in PSL_COLUMNS).

    Returns
    -------
    float
        Bad bases per 1000 aligned bases; 0 for an empty alignment.
    """
    q_ali = h.qEnd - h.qStart
    t_ali = h.tEnd - h.tStart
    if min(q_ali, t_ali) <= 0:
        return 0
    size_dif = max(q_ali - t_ali, 0)
    total = h.matches + h.repMatches + h.misMatches
    if total == 0:
        return 0
    return (
        1000 * (h.misMatches + h.qNumInsert + round(3 * math.log(1 + size_dif)))
    ) / total


def run_blat(blat, db, queries, extra_args):
    """
    Align all queries to the genome with standalone BLAT in a single run.

    One run loads the database once, which dominates the run time for a
    whole genome. Queries and output go to a temporary directory.

    Parameters
    ----------
    blat : str
        Path to the BLAT binary.
    db : str
        BLAT database (.2bit or FASTA).
    queries : dict of str to str
        Query name (audit-table index as str) to sequence.
    extra_args : str
        Additional BLAT arguments, whitespace-separated.

    Returns
    -------
    pandas.DataFrame
        One row per PSL hit (PSL_COLUMNS) plus "identity" (%, as on the UCSC
        BLAT web page), "score" (pslScore: matches + repMatches/2 - mismatches
        - query and target inserts) and "query_cov" (aligned fraction of the
        query).

    Raises
    ------
    subprocess.CalledProcessError
        If BLAT exits with an error.
    """
    with tempfile.TemporaryDirectory() as tmp:
        fa = os.path.join(tmp, "queries.fa")
        psl = os.path.join(tmp, "hits.psl")
        with open(fa, "w") as fh:
            for name, seq in queries.items():
                fh.write(f">{name}\n{seq}\n")
        cmd = [blat, db, fa, psl, "-noHead", *extra_args.split()]
        logger.info("running: %s", " ".join(cmd))
        subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
        hits = pd.read_csv(psl, sep="\t", header=None, names=PSL_COLUMNS)
    hits["qName"] = hits["qName"].astype(str)
    if hits.empty:
        # apply() on an empty frame returns a frame, not a column
        return hits.assign(identity=[], score=[], query_cov=[])
    hits["identity"] = 100.0 - hits.apply(psl_milli_bad, axis=1) * 0.1
    hits["score"] = (
        hits.matches
        + hits.repMatches // 2
        - hits.misMatches
        - hits.qNumInsert
        - hits.tNumInsert
    )
    hits["query_cov"] = (hits.qEnd - hits.qStart) / hits.qSize
    return hits


def source_pairs(hits, args, with_identity=False):
    """
    Find candidate source elements (LTR pairs) among one query's BLAT hits.

    Hits qualify with identity > args.min_identity, query coverage >=
    args.min_query_cov and a genome span of at most args.max_hit_span bp
    (0: no limit). Hits scoring within args.score_tolerance (a fraction) of
    the best qualifying score are best hits; each is paired with every
    qualifying hit on the same chromosome and strand whose start lies
    args.pair_min to args.pair_max bp away, i.e. the other LTR of the same
    full-length element (rule 5).

    Parameters
    ----------
    hits : pandas.DataFrame
        BLAT hits of one query, from run_blat().
    args : argparse.Namespace
        Parsed arguments (min_identity, min_query_cov, max_hit_span,
        score_tolerance, pair_min, pair_max).
    with_identity : bool
        Also return the BLAT identities of the two LTR hits of each pair and
        each pair's summed score.

    Returns
    -------
    tuple
        (qualifying hits as a DataFrame, list of unique pairs as (chrom,
        start, end, strand) with 1-based start and end spanning both LTRs,
        best first: highest summed score of the two LTR hits, then by
        position, as text, for equal scores). With with_identity, two more
        elements: a dict from pair to the identities (%) of the two LTR hits
        that give its score, highest first, and a dict from pair to that
        summed score.
    """
    ok = hits[
        (hits.identity > args.min_identity) & (hits.query_cov >= args.min_query_cov)
    ]
    if args.max_hit_span:
        ok = ok[(ok.tEnd - ok.tStart) <= args.max_hit_span]
    if ok.empty:
        return (ok, [], {}, {}) if with_identity else (ok, [])
    best = ok[ok.score >= ok.score.max() * (1 - args.score_tolerance)]
    pairs = {}  # pair -> summed score of its two LTR hits
    identity = {}  # pair -> identities of those two hits
    for _, h in best.iterrows():
        partners = ok[
            (ok.tName == h.tName)
            & (ok.strand == h.strand)
            & ((ok.tStart - h.tStart).abs().between(args.pair_min, args.pair_max))
        ]
        for _, m in partners.iterrows():
            pair = (h.tName, min(h.tStart, m.tStart) + 1, max(h.tEnd, m.tEnd), h.strand)
            if h.score + m.score > pairs.get(pair, 0):
                pairs[pair] = h.score + m.score
                identity[pair] = tuple(sorted((h.identity, m.identity), reverse=True))
    ranked = sorted(pairs, key=lambda p: (-pairs[p], p))
    return (ok, ranked, identity, pairs) if with_identity else (ok, ranked)


def snap_to_repeats(pair, repeats, max_dist, min_inward=50):
    """
    Move the outer edges of a source pair to the nearest RepeatMasker edges.

    BLAT edges can fall a few bp inside the element: LTR bases that match the
    genome at the insertion site are aligned as genome there, so they are
    missing from the clip query (the same microhomology that lengthens the
    TSD). The left edge moves to the start of the record that starts within
    max_dist bp of it and extends at least min_inward bp into the element;
    the right edge likewise to a record's end. An edge without such a record
    is kept.

    Parameters
    ----------
    pair : tuple
        (chrom, start, end, strand) from source_pairs(), 1-based inclusive.
    repeats : dict of str to pandas.DataFrame or None
        Output of read_repeats(); None leaves the pair unchanged.
    max_dist : int
        Largest edge shift in bp; 0 disables snapping.
    min_inward : int
        Minimum bp a record must extend into the element, so that a short
        neighbouring repeat that merely touches the edge is not used.

    Returns
    -------
    tuple
        (pair with snapped edges, edge origin: "rmsk", "BLAT" or
        "rmsk/BLAT" / "BLAT/rmsk" for left/right).
    """
    chrom, start, end, strand = pair
    rep = repeats.get(chrom) if repeats is not None and max_dist > 0 else None
    if rep is None:
        return pair, "BLAT"
    left = rep[
        ((rep.start - (start - 1)).abs() <= max_dist)
        & (rep.end >= start - 1 + min_inward)
    ]
    right = rep[((rep.end - end).abs() <= max_dist) & (rep.start <= end - min_inward)]
    origin = []
    if len(left):
        start = int(left.loc[(left.start - (start - 1)).abs().idxmin(), "start"]) + 1
        origin.append("rmsk")
    else:
        origin.append("BLAT")
    if len(right):
        end = int(right.loc[(right.end - end).abs().idxmin(), "end"])
        origin.append("rmsk")
    else:
        origin.append("BLAT")
    return (chrom, start, end, strand), (
        origin[0] if origin[0] == origin[1] else "/".join(origin)
    )


# (rule, output column, what the rule checks, [(parameter, meaning), ...]);
# "{...}" placeholders are filled with the values used in the run.
RULES = [
    (
        "1",
        "rule1_ltr_coverage",
        "LTR coverage: at least one concordant soft clip longer than "
        "{min_ltr_len} bp on both the right and the left side of the site.",
        [("min_ltr_len", "minimum LTR clip length, bp (exclusive)")],
    ),
    (
        "2",
        "rule2_not_repetitive",
        "Not in a repeat: no RepeatMasker element whose name, class or family "
        "matches '{repeat_pattern}' overlaps the TSD extended by {repeat_flank} "
        "bp on each side. Insertions into other repeats pass; all overlapping "
        "repeats are listed in 'overlapping_repeats', the ones that fail the "
        "rule in 'blocking_repeats'. Empty when no RepeatMasker file is given.",
        [
            ("repeat_pattern", "regex on repeat name/class/family ('.' = any)"),
            ("repeat_flank", "bp added to each side of the TSD"),
            ("rmsk", "RepeatMasker annotation"),
        ],
    ),
    (
        "3",
        "rule3_concordant_ltr_start",
        "Concordant LTR start: the clips near the site start the LTR at the "
        "same place. A clip whose junction is d bp from the breakpoint is "
        "concordant if |d| <= {max_shift} and, after correcting for d, its "
        "first bases match the consensus (<= 10% mismatches over up to 20 bp). "
        "Both sides need clips, and at most {max_discordant_frac} of all clips "
        "may be discordant (fraction in 'discordant_frac').",
        [
            ("max_shift", "largest junction shift of a concordant clip, bp"),
            (
                "max_discordant_frac",
                "largest fraction of discordant clips (inclusive; 0: none)",
            ),
        ],
    ),
    (
        "4",
        "rule4_tsd",
        "Target site duplication: the right breakpoint lies inside or past the "
        "left one, and the duplicated stretch is {min_tsd}-{max_tsd} bp. A "
        "base at the LTR terminus that matches the genome is absorbed into "
        "the alignment, so the TSD can be 1-2 bp longer than the true one.",
        [
            ("min_tsd", "shortest TSD, bp (inclusive)"),
            ("max_tsd", "longest TSD, bp (inclusive)"),
        ],
    ),
    (
        "5",
        "rule5_source_ltr_pair",
        "Source LTR pair: the right-clip consensus followed by the left-clip "
        "consensus (each cut to {max_query_side} bp next to the junction) is "
        "aligned to the genome with BLAT. Hits with identity > {min_identity}% "
        "covering >= {min_query_cov} of the query and spanning <= "
        "{max_hit_span} bp qualify; hits within {score_tolerance} of the best "
        "score are best hits. A best hit with another qualifying hit on the "
        "same chromosome and strand {pair_min}-{pair_max} bp away is a "
        "candidate source (both LTRs of one element). Candidates are ranked "
        "by the summed score of their two LTR hits ('source_score'); "
        "'n_tied_candidates' counts those with the source's score, among "
        "which the order (chromosome name as text, then position) is "
        "arbitrary. Source edges are moved to RepeatMasker edges within "
        "{snap_max} bp.",
        [
            ("max_query_side", "bp of each clip consensus in the query (0: all)"),
            ("min_identity", "minimum BLAT identity, % (exclusive)"),
            ("min_query_cov", "minimum fraction of the query covered"),
            ("max_hit_span", "largest genome span of a hit, bp (0: no limit)"),
            ("score_tolerance", "fraction of the best score for best hits"),
            ("pair_min", "minimum distance between the two LTR hits, bp"),
            ("pair_max", "maximum distance between the two LTR hits, bp"),
            ("snap_max", "snap source edges to RepeatMasker within N bp (0: off)"),
            ("blat_args", "extra BLAT arguments"),
            ("blat_db", "BLAT database (empty: the reference FASTA)"),
        ],
    ),
    (
        "6",
        "on_strain_segment",
        "Not on a strain segment; the site fails when on_strain_segment is "
        "TRUE. Rule 6 does not change possible_novel_insertion and is "
        "applied per output instead (e.g. the circos plot). TRUE when the site's sample has a cluster "
        "of single-mouse sites on the same chromosome whose span includes the "
        "site (cluster_tests.tsv from strain_segments.py), and the cluster's "
        "SNP test has q <= {max_cluster_q} with either odds ratio >= "
        "{min_cluster_odds}, or a site density at least {min_density_fold} "
        "times the sample's genome-wide density (density_fold) with density "
        "q <= {max_cluster_q}. The second path catches densely clustered "
        "sites with a weak SNP signal, e.g. a segment from a strain close to "
        "the reference. The sample then "
        "carries a segment from a non-reference strain background there, and "
        "the site is probably an inherited IAP polymorphism of that strain, "
        "not a somatic insertion. 'strain_segment' gives the cluster span, "
        "odds ratio, q and density fold, also for clusters below the "
        "thresholds. FALSE for "
        "all sites when no cluster file is given or no cluster was found.",
        [
            ("cluster_tests", "cluster_tests.tsv (empty or missing: no clusters)"),
            ("max_cluster_q", "largest cluster q-value (inclusive)"),
            ("min_cluster_odds", "smallest cluster odds ratio (inclusive)"),
            (
                "min_density_fold",
                "smallest site-density fold when the odds ratio is lower",
            ),
        ],
    ),
    (
        "all",
        "possible_novel_insertion",
        "TRUE when every evaluated rule passes; 'failed_rules' and "
        "'rules_not_evaluated' say why it is not. It ignores rule 6. "
        "Clips are soft clips of at "
        "least {min_clip_len} bp whose junction lies within {window} bp of "
        "first_bp. Sites whose 'mouse' matches no sample (e.g. 'multi') are "
        "not evaluated and never flagged; with multi_sources, 'multi' sites "
        "are evaluated on the clips of all samples pooled (to find their "
        "source for the VAF) but still never flagged.",
        [
            ("window", "bp around first_bp searched for clips"),
            ("min_clip_len", "shortest soft clip counted, bp"),
            ("multi_sources", "evaluate 'multi' sites on all samples' clips"),
        ],
    ),
]


def read_clusters(path):
    """
    Clusters of single-mouse sites from strain_segments.py.

    Parameters
    ----------
    path : str or None
        cluster_tests.tsv; None or a missing file mean no clusters.

    Returns
    -------
    pandas.DataFrame
        sample, chrom, start, end, odds_ratio, q, density_fold, density_q
        (possibly empty; the density columns are NaN in files written
        without the density test).
    """
    cols = ["sample", "chrom", "start", "end", "odds_ratio", "q"]
    cols += ["density_fold", "density_q"]
    if not path:
        return pd.DataFrame(columns=cols)
    if not os.path.isfile(path):
        logger.info("%s does not exist: no strain-segment clusters", path)
        return pd.DataFrame(columns=cols)
    c = pd.read_csv(path, sep="\t", dtype={"sample": str, "chrom": str})
    return c.reindex(columns=cols)


def strain_segment_columns(audit, clusters, args):
    """
    Rule 6 for every audit row (see module docstring).

    Returns
    -------
    pandas.DataFrame
        "strain_segment" (cluster span, odds ratio and q, or "") and
        "on_strain_segment" (bool), indexed like ``audit``.
    """
    seg = pd.Series("", index=audit.index, dtype=object)
    on = pd.Series(False, index=audit.index, dtype=bool)
    mouse = audit["mouse"].astype(str)
    chrom = audit["seqname"].astype(str)
    pos = audit["first_bp"]
    for c in clusters.itertuples():
        hit = (mouse == c.sample) & (chrom == c.chrom)
        hit &= (pos >= c.start) & (pos <= c.end)
        if not hit.any():
            continue
        seg[hit] = (
            f"{c.chrom}:{c.start}-{c.end} (OR {c.odds_ratio:g}, q {c.q:.2g}, "
            f"density {c.density_fold:g}x)"
        )
        snp_block = c.odds_ratio >= args.min_cluster_odds
        dense = (
            c.density_q <= args.max_cluster_q
            and c.density_fold >= args.min_density_fold
        )
        on[hit] = bool(c.q <= args.max_cluster_q and (snp_block or dense))
    logger.info(
        "Rule 6: %d sites in a cluster, %d on a strain segment "
        "(q <= %g, odds ratio >= %g or density >= %gx)",
        (seg != "").sum(),
        on.sum(),
        args.max_cluster_q,
        args.min_cluster_odds,
        args.min_density_fold,
    )
    return pd.DataFrame({"strain_segment": seg, "on_strain_segment": on})


def rules_table(args):
    """
    Explanation of the rules with the parameter values used in this run.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed arguments, with the parser defaults in ``args.defaults``.

    Returns
    -------
    pandas.DataFrame
        One row per rule parameter; the rule text is on the first row of
        each rule.
    """
    values = {k: v for k, v in vars(args).items() if k != "defaults"}
    rows = []
    for rule, column, text, params in RULES:
        for i, (dest, meaning) in enumerate(params):
            value, default = values[dest], args.defaults[dest]
            rows.append(
                {
                    "rule": rule if i == 0 else "",
                    "column": column if i == 0 else "",
                    "description": text.format(**values) if i == 0 else "",
                    "parameter": "--" + dest.replace("_", "-"),
                    "meaning": meaning,
                    "value": "" if value is None else str(value),
                    "default": "" if default is None else str(default),
                    "changed": value != default,
                }
            )
    return pd.DataFrame(rows)


def evaluate_site(bams, row, args, genome, repeats, repeat_re):
    """
    Apply rules 1-4 to one site and build its rule-5 BLAT query.

    Parameters
    ----------
    bams : list of pysam.AlignmentFile
        BAMs whose clips are pooled: the site's sample, or all samples for a
        "multi" site.
    row : pandas.Series
        Audit table row ("seqname", "first_bp").
    args : argparse.Namespace
        Parsed arguments.
    genome : pysam.FastaFile
        Reference, for the TSD sequence.
    repeats : dict or None
        RepeatMasker intervals per chromosome (rule 2), or None.
    repeat_re : re.Pattern
        Repeats that fail rule 2.

    Returns
    -------
    tuple
        (res, query): the new columns of the site, and the BLAT query or None.
    """
    seqname, first_bp = str(row["seqname"]), int(row["first_bp"])
    right, left = Side(), Side()
    for bam in bams:
        r, l = collect_clips(bam, seqname, first_bp, args.window, args.min_clip_len)
        right.clips.extend(r.clips)
        left.clips.extend(l.clips)

    evaluate_side(right, first_bp, args.max_shift, toward_genome=-1)
    evaluate_side(left, first_bp, args.max_shift, toward_genome=+1)
    res = {
        "evaluated": True,
        "n_right_clips": len(right.clips),
        "n_left_clips": len(left.clips),
        "right_breakpoint": right.breakpoint,
        "left_breakpoint": left.breakpoint,
        "right_ltr_max_len": right.max_ltr_len,
        "left_ltr_max_len": left.max_ltr_len,
        "rule1_ltr_coverage": right.max_ltr_len > args.min_ltr_len
        and left.max_ltr_len > args.min_ltr_len,
    }

    # rule 4 (TSD) first: rule 2 uses its interval
    tsd_start, tsd_end = left.breakpoint, right.breakpoint
    if tsd_start is not None and tsd_end is not None:
        tsd_len = tsd_end - tsd_start + 1
        res["tsd"] = f"{seqname}:{tsd_start}-{tsd_end}"
        res["tsd_len"] = tsd_len
        res["tsd_seq"] = (
            genome.fetch(seqname, tsd_start - 1, tsd_end).upper() if tsd_len > 0 else ""
        )
        res["rule4_tsd"] = args.min_tsd <= tsd_len <= args.max_tsd
    else:
        res["rule4_tsd"] = False

    if repeats is not None:
        lo = (tsd_start if tsd_start is not None else first_bp) - 1
        hi = tsd_end if tsd_end is not None else first_bp
        lo, hi = lo - args.repeat_flank, hi + args.repeat_flank
        rep = repeats.get(seqname)
        hit = rep[(rep.start < hi) & (rep.end > lo)] if rep is not None else []
        res["overlapping_repeats"] = ";".join(hit["name"]) if len(hit) else ""
        blocking = (
            [
                n
                for n, f in zip(hit["name"], hit["family"])
                if repeat_re.search(f"{n}/{f}")
            ]
            if len(hit)
            else []
        )
        res["blocking_repeats"] = ";".join(blocking)
        res["rule2_not_repetitive"] = not blocking

    n_discordant = right.n_discordant + left.n_discordant
    n_clips = len(right.clips) + len(left.clips)
    res["n_discordant_clips"] = n_discordant
    res["discordant_frac"] = round(n_discordant / n_clips, 4) if n_clips else None
    res["rule3_concordant_ltr_start"] = (
        bool(right.clips and left.clips)
        and n_discordant <= args.max_discordant_frac * n_clips
    )

    q = None
    if right.consensus and left.consensus:
        # both consensuses are junction-first, so [:n] keeps the
        # n bp next to the junction; the left one is reversed
        # back to the + strand
        n = args.max_query_side or None
        q = right.consensus[:n] + left.consensus[:n][::-1]
        res["blat_query"] = q
    res["rule5_source_ltr_pair"] = False
    return res, q


def main():
    args = parse_args()
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")

    blat = shutil.which(args.blat)
    if blat is None:
        sys.exit(f"ERROR: BLAT binary not found: {args.blat}")
    for path in args.bam + [args.genome]:
        if not os.path.isfile(path):
            sys.exit(f"ERROR: file not found: {path}")

    audit = pd.read_excel(args.audit_xlsx)
    bam_of = dict(zip(args.sample, args.bam))
    genome = pysam.FastaFile(args.genome)
    repeat_re = re.compile(args.repeat_pattern)
    repeats = (
        read_repeats(args.rmsk, set(audit["seqname"].astype(str)))
        if args.rmsk
        else None
    )

    results = {}  # audit index -> dict of new columns
    queries = {}  # audit index (as str) -> BLAT query
    for sample, bam_path in bam_of.items():
        rows = audit[audit["mouse"].astype(str) == sample]
        logger.info("%s: %d sites", sample, len(rows))
        with pysam.AlignmentFile(bam_path) as bam:
            for idx, row in rows.iterrows():
                results[idx], q = evaluate_site(
                    [bam], row, args, genome, repeats, repeat_re
                )
                if q:
                    queries[str(idx)] = q

    # "multi" sites (found in several samples): clips of all samples pooled,
    # to find the source of these inherited insertions (VAF control)
    multi = audit.index[audit["mouse"].astype(str) == "multi"]
    if args.multi_sources and len(multi):
        logger.info("multi: %d sites, clips of %d samples", len(multi), len(bam_of))
        bams = [pysam.AlignmentFile(p) for p in bam_of.values()]
        try:
            for idx in multi:
                results[idx], q = evaluate_site(
                    bams, audit.loc[idx], args, genome, repeats, repeat_re
                )
                if q:
                    queries[str(idx)] = q
        finally:
            for bam in bams:
                bam.close()

    if queries:
        hits = run_blat(blat, args.blat_db or args.genome, queries, args.blat_args)
        if repeats is not None:
            # source elements can lie on chromosomes without a candidate site
            loaded = set(audit["seqname"].astype(str))
            repeats.update(read_repeats(args.rmsk, set(hits["tName"]) - loaded))
        for name, h in hits.groupby("qName"):
            ok, pairs, pair_identity, pair_score = source_pairs(
                h, args, with_identity=True
            )
            res = results[int(name)]
            if not ok.empty:
                top = ok.sort_values(["score", "identity"], ascending=False).iloc[0]
                res["best_hit"] = f"{top.tName}:{top.tStart + 1}-{top.tEnd}"
                res["best_hit_identity"] = round(top.identity, 1)
                res["best_hit_query_cov"] = round(top.query_cov, 3)
            res["n_source_candidates"] = len(pairs)
            if pairs:
                # identity of the selected source's two LTR hits; best_hit
                # can be another element (e.g. a solo LTR scoring higher)
                ids = pair_identity[pairs[0]]
                # unrounded: calculate_vaf.R compares it with --identical-min
                res["source_identity"] = min(ids)
                res["source_ltr_identities"] = ";".join(f"{i:.1f}" for i in ids)
                # candidates tied with the source on score are ordered only
                # by position: the source is then one pick among equals
                scores = [pair_score[p] for p in pairs]
                res["source_score"] = scores[0]
                res["n_tied_candidates"] = scores.count(scores[0])
                res["source_candidate_scores"] = ";".join(
                    str(s) for s in scores[: args.max_candidates]
                )
                snapped = [snap_to_repeats(p, repeats, args.snap_max) for p in pairs]
                pairs = [p for p, _ in snapped]
                listed = [f"{c}:{s}-{e}({st})" for c, s, e, st in pairs]
                res["source"] = f"{pairs[0][0]}:{pairs[0][1]}-{pairs[0][2]}"
                res["source_edges"] = snapped[0][1]
                res["source_candidates"] = ";".join(listed[: args.max_candidates])
                res["source_unique"] = len(pairs) == 1
                res["rule5_source_ltr_pair"] = True

    rules = {
        "1": "rule1_ltr_coverage",
        "2": "rule2_not_repetitive",
        "3": "rule3_concordant_ltr_start",
        "4": "rule4_tsd",
        "5": "rule5_source_ltr_pair",
    }
    is_multi = audit["mouse"].astype(str) == "multi"
    for idx, res in results.items():
        failed = [k for k, col in rules.items() if col in res and not res[col]]
        res["failed_rules"] = ",".join(failed)
        res["rules_not_evaluated"] = ",".join(
            k for k, c in rules.items() if c not in res
        )
        # inherited ("multi") sites are evaluated only for their source
        res["possible_novel_insertion"] = not failed and not is_multi[idx]

    new = pd.DataFrame.from_dict(results, orient="index").convert_dtypes()
    # no site evaluated (e.g. an empty audit table): the flag columns are
    # still written, all FALSE
    new = new.reindex(
        columns=list(new.columns)
        + [c for c in ("evaluated", "possible_novel_insertion") if c not in new]
    )
    # "source" is only set for sites with a source pair; keep the column when
    # there is none, for cluster_source_coverage.R
    if "source" not in new:
        new["source"] = pd.Series(pd.NA, index=new.index, dtype="string")
    out = audit.join(new).join(
        strain_segment_columns(audit, read_clusters(args.cluster_tests), args)
    )
    # rows not evaluated (no BAM for their "mouse", or "multi" without
    # --multi-sources) are never flagged
    for col in ("evaluated", "possible_novel_insertion"):
        out[col] = out[col].fillna(False).astype(bool)
    if args.output.endswith(".xlsx"):
        rules = rules_table(args)
        with pd.ExcelWriter(args.output, engine="openpyxl") as xl:
            out.to_excel(xl, sheet_name="insertions", index=False)
            rules.to_excel(xl, sheet_name="rules", index=False)
            # Cells are already Excel booleans, but without a number format
            # some viewers (e.g. LibreOffice) show them as 1/0.
            for name, df in (("insertions", out), ("rules", rules)):
                ws = xl.sheets[name]
                for i, col in enumerate(df.columns, start=1):
                    if pd.api.types.is_bool_dtype(df[col]):
                        for (cell,) in ws.iter_rows(
                            min_row=2, min_col=i, max_col=i, max_row=len(df) + 1
                        ):
                            cell.number_format = '"TRUE";"TRUE";"FALSE"'
            ws = xl.sheets["rules"]
            widths = {"A": 6, "B": 28, "C": 80, "D": 20, "E": 50, "F": 30, "G": 20}
            for letter, width in widths.items():
                ws.column_dimensions[letter].width = width
            for (cell,) in ws.iter_rows(min_row=2, min_col=3, max_col=3):
                cell.alignment = Alignment(wrap_text=True, vertical="top")
    else:
        out.to_csv(args.output, sep="\t", index=False)
    logger.info(
        "%d of %d sites evaluated, %d flagged as possible novel insertions -> %s",
        out["evaluated"].sum(),
        len(out),
        out["possible_novel_insertion"].sum(),
        args.output,
    )


if __name__ == "__main__":
    main()
