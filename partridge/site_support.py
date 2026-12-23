"""
Count the insertion support of every candidate site in every sample, also in
samples where the site was not called.

collect_insertions.R calls a site in a sample only when that sample has
junction reads at both LTR ends (and its "n", the VAF numerator, exists only
for those samples). A relative that carries an inherited insertion at low
coverage, or with reads at one LTR end only, therefore has no call and looks
like it lacks the insertion. This script counts the junction molecules of
every site in every sample from the per-sample isa_hmmer2.py output, so that
classify_inheritance.R can test, per sample, whether it carries the site.

Counting is the same as for "n" in collect_insertions.R (novel_sites()), so
the counts are comparable with the VAF numerator:
  - reads whose LTR match is adjacent to or overlaps the genomic alignment
    (bp.delta <= 0);
  - the barcode is the UMI from the read name when the name ends in A/C/G/T
    (its last 9 characters), otherwise the sequence-derived barcode of
    isa_hmmer2.py;
  - one molecule per barcode and junction (LTR end + position);
  - the site's count is the sum of the molecules over its junctions.
A junction belongs to a site when it is on the same chromosome, has the
site's orientation (ltr.end F for strand +, R for strand -) and lies within
--window bp of the site's span: first_bp to the furthest of its right and
left breakpoints (flag_novel_insertions.py), or first_bp alone without them.
In the sample where a site was called this gives (nearly) the same count as
"n"; junctions of that sample's site that lie further away (single-linkage
chains in collect_insertions.R can span more) are not counted, so
classify_inheritance.R takes "n" from vaf.xlsx for the samples with a call
and uses these counts only for the samples without one.

Input
-----
--sites  table of sites (.xlsx, first sheet, or tab-separated text) with the
         columns name, strand, seqname and first_bp, and optionally
         right_breakpoint and left_breakpoint; e.g. results/vaf/vaf.xlsx.
         Each name/strand pair is counted once.
--tsv    the <Expt.ID>.isa.tsv files of isa_hmmer2.py; the sample is the file
         name without .isa.tsv.

Output
------
Tab-separated table, one row per site and sample: name, strand, Expt.ID, n
(molecules) and n_junctions (junction positions with molecules).
"""

import argparse
import logging
import os
import sys

import numpy as np
import pandas as pd

logger = logging.getLogger("site_support")

TSV_COLUMNS = ["rname", "barcode", "seqname", "breakpoint", "ltr.end", "bp.delta"]


def parse_args(argv=None):
    p = argparse.ArgumentParser(
        prog="site_support.py",
        description="Junction molecules of every site in every sample.",
    )
    p.add_argument("--sites", required=True, help="site table (.xlsx or .tsv)")
    p.add_argument(
        "--tsv", required=True, nargs="+", help="isa_hmmer2.py <Expt.ID>.isa.tsv files"
    )
    p.add_argument(
        "--window",
        type=int,
        default=20,
        help="junctions up to this many bp outside the site's span count (default 20)",
    )
    p.add_argument("--output", required=True, help="output .tsv")
    args = p.parse_args(argv)
    if args.window < 0:
        p.error("--window must be >= 0")
    return args


def read_sites(path):
    """Unique sites with their span (lo, hi) and orientation (F/R)."""
    if path.endswith(".xlsx"):
        df = pd.read_excel(path, dtype={"seqname": str, "name": str})
    else:
        df = pd.read_csv(path, sep="\t", dtype={"seqname": str, "name": str})
    missing = {"name", "strand", "seqname", "first_bp"} - set(df.columns)
    if missing:
        sys.exit(f"{path} lacks column(s): {', '.join(sorted(missing))}")
    df = df.drop_duplicates(["name", "strand"]).copy()
    bounds = [
        pd.to_numeric(df[c], errors="coerce")
        for c in ["first_bp", "right_breakpoint", "left_breakpoint"]
        if c in df.columns
    ]
    bounds = pd.concat(bounds, axis=1)
    df["lo"] = bounds.min(axis=1)
    df["hi"] = bounds.max(axis=1)
    bad = df["lo"].isna() | ~df["strand"].isin(["+", "-"])
    if bad.any():
        logger.warning(
            "%d site(s) without a coordinate or strand are not counted", bad.sum()
        )
        df = df[~bad]
    df["dir"] = np.where(df["strand"] == "+", "F", "R")
    return df[["name", "strand", "seqname", "dir", "lo", "hi"]].reset_index(drop=True)


def junction_molecules(path):
    """Molecules per junction (seqname, dir, breakpoint) of one isa.tsv file."""
    d = pd.read_csv(
        path,
        sep="\t",
        usecols=TSV_COLUMNS,
        dtype={"seqname": str, "rname": str, "barcode": str, "ltr.end": str},
    )
    d = d[d["bp.delta"] < 1]
    # UMI from the read name where it carries one (collect_insertions.R)
    has_umi = d["rname"].str[-1:].isin(["A", "C", "G", "T"])
    d["barcode"] = d["barcode"].where(~has_umi, d["rname"].str[-9:])
    d["dir"] = d["ltr.end"].str[1]
    mol = d.drop_duplicates(["ltr.end", "seqname", "breakpoint", "barcode"])
    return (
        mol.groupby(["seqname", "dir", "breakpoint"], sort=True)
        .size()
        .rename("n")
        .reset_index()
    )


def count_sites(sites, junctions, window):
    """Molecules and junction positions of every site in one sample."""
    n = np.zeros(len(sites), dtype=int)
    n_junctions = np.zeros(len(sites), dtype=int)
    for (seqname, dir_), idx in sites.groupby(["seqname", "dir"]).groups.items():
        j = junctions[(junctions["seqname"] == seqname) & (junctions["dir"] == dir_)]
        if j.empty:
            continue
        pos = j["breakpoint"].to_numpy()
        cum = np.concatenate([[0], np.cumsum(j["n"].to_numpy())])
        lo = sites.loc[idx, "lo"].to_numpy() - window
        hi = sites.loc[idx, "hi"].to_numpy() + window
        first = np.searchsorted(pos, lo, side="left")
        last = np.searchsorted(pos, hi, side="right")
        n[idx] = cum[last] - cum[first]
        n_junctions[idx] = last - first
    return n, n_junctions


def main(argv=None):
    logging.basicConfig(
        level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s"
    )
    args = parse_args(argv)
    sites = read_sites(args.sites)
    logger.info("%d site(s) from %s", len(sites), args.sites)
    out = []
    for path in args.tsv:
        sample = os.path.basename(path)
        if not sample.endswith(".isa.tsv"):
            sys.exit(f"{path}: file name must end in .isa.tsv")
        sample = sample[: -len(".isa.tsv")]
        junctions = junction_molecules(path)
        n, n_junctions = count_sites(sites, junctions, args.window)
        out.append(
            pd.DataFrame(
                {
                    "name": sites["name"],
                    "strand": sites["strand"],
                    "Expt.ID": sample,
                    "n": n,
                    "n_junctions": n_junctions,
                }
            )
        )
        logger.info(
            "%s: %d junction position(s); %d site(s) with molecules",
            sample,
            len(junctions),
            (n > 0).sum(),
        )
    out = pd.concat(out, ignore_index=True)
    out.to_csv(args.output, sep="\t", index=False)
    logger.info("wrote %d row(s) to %s", len(out), args.output)


if __name__ == "__main__":
    main()
