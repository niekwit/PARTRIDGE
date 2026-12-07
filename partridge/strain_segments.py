"""
Detect chromosome segments from a non-reference strain background in
individual samples, and test whether clusters of single-mouse insertion
sites lie on such segments.

Background
----------
Single-mouse insertion sites are candidate somatic insertions, but a sample
that carries a chromosome segment from another strain (e.g. 129 instead of
C57BL/6) also carries that strain's polymorphic IAP insertions, which are
absent from the reference genome and from the other mice. They look like
single-mouse "novel" insertions with germline read support and cluster
along the segment. The segment itself shows up as a block of heterozygous
(one copy) or homozygous non-reference SNPs in that sample only.

Input
-----
--vcf          joint SNP calls of all samples (bcftools mpileup --ignore-RG,
               so sample names are BAM paths; the sample is the BAM basename
               without .bam), indexed
--aggregated   aggregated_insertions_table.xlsx from collect_insertions.R
               (columns Expt.ID, seqname, first_bp, n, n_mice)
--exclude-bed  RepeatMasker BED; SNPs inside repeats are dropped (in capture
               data most of them are paralogue noise)
--fai          FASTA index of the genome; chromosome lengths for the site-
               density test (without it the test is skipped)
--chroms       chromosomes of the genome size in the density test (default:
               the chromosomes in the VCF)

SNP filter
----------
Biallelic SNPs with QUAL >= --min-qual outside repeats. A genotype counts
when the sample has >= --min-dp reads at the SNP. Only SNPs genotyped in at
least --min-called-frac of the samples and non-reference in 1 to
--max-nonref-frac of them (at least 1) are used: SNPs non-reference in most
samples are differences between the colony background and the reference
genome and say nothing about which sample carries which segment.
SNPs within --site-flank bp of any insertion site in the aggregated table
(any sample) are dropped: next to a junction, LTR or microhomology bases
aligned as mismatches instead of being soft-clipped would appear as
heterozygous SNPs in exactly the samples that carry the insertion.

Output (in --outdir)
--------------------
snp_bins.tsv           per sample and --bin-size bin: genotyped SNPs (called),
                       heterozygous (het) and homozygous non-reference (hom)
                       SNPs and their fractions; input of plot_snp_blocks.R
single_mouse_sites.tsv the single-mouse insertion sites (n_mice == 1)
cluster_tests.tsv      only written when there are clusters: per sample and
                       chromosome with >= --min-sites single-mouse sites, the
                       span from the first to the last site, the sample's
                       heterozygous / homozygous fractions there, the other
                       samples' non-reference fraction over the same span,
                       and a one-sided Fisher's exact test (scipy) of
                       [non-ref, ref] x [sample, other samples pooled], with
                       Benjamini-Hochberg q-values across clusters
                       (statsmodels). A large odds ratio and small q mean the
                       cluster lies on a segment from another background,
                       i.e. its insertions are probably inherited.
                       Site density: whether the sample's single-mouse sites
                       are denser in the span than across its genome. The
                       span is set by its first and last site, so the other
                       k - 2 of the cluster's k sites are tested against the
                       sample's other n - 2 single-mouse sites (on --chroms)
                       with a one-sided binomial test (scipy), success
                       probability = span / genome size; density_fold is
                       ((k - 2) / (n - 2)) / (span / genome size), with BH
                       q-values across clusters. Somatic insertions are
                       expected to be spread over the genome; a dense cluster
                       with even a weak SNP signal points to a segment from a
                       strain close to the reference (few SNPs).
"""

import argparse
import logging
import math
import os
import subprocess
import sys
from io import StringIO

import numpy as np
import pandas as pd
from scipy.stats import binomtest, fisher_exact
from statsmodels.stats.multitest import multipletests

logger = logging.getLogger("strain_segments")


def parse_args():
    p = argparse.ArgumentParser(
        prog="strain_segments.py",
        description=(
            "Non-reference SNP blocks per sample and a test of whether clusters "
            "of single-mouse insertion sites lie on them."
        ),
    )
    p.add_argument("--vcf", required=True, help="indexed joint SNP VCF")
    p.add_argument("--aggregated", required=True, help="aggregated insertions xlsx")
    p.add_argument("--exclude-bed", help="RepeatMasker BED (SNPs inside are dropped)")
    p.add_argument("--outdir", required=True)
    p.add_argument("--fai", help="FASTA index (chromosome lengths, density test)")
    p.add_argument(
        "--chroms",
        nargs="+",
        help="chromosomes of the genome size in the density test (default: "
        "those in the VCF)",
    )
    p.add_argument("--bcftools", default="bcftools")
    p.add_argument("--min-qual", type=float, default=50)
    p.add_argument("--min-dp", type=int, default=8)
    p.add_argument(
        "--min-called-frac",
        type=float,
        default=0.75,
        help="fraction of samples a SNP must be genotyped in (rounded up)",
    )
    p.add_argument(
        "--max-nonref-frac",
        type=float,
        default=0.33,
        help="largest fraction of samples non-reference at a SNP (rounded "
        "down, at least 1)",
    )
    p.add_argument("--bin-size", type=int, default=5_000_000)
    p.add_argument(
        "--min-sites",
        type=int,
        default=5,
        help="single-mouse sites on one chromosome that make a cluster",
    )
    p.add_argument(
        "--site-flank",
        type=int,
        default=1000,
        help="drop SNPs within this many bp of any insertion site (0: keep all)",
    )
    return p.parse_args()


def near_sites(pos, sites, flank):
    """Mask of SNPs within flank bp of any insertion site (chrom, first_bp)."""
    near = np.zeros(len(pos), dtype=bool)
    if flank <= 0:
        return near
    for chrom, g in sites.groupby("chrom"):
        on = (pos["chrom"] == chrom).to_numpy()
        if not on.any():
            continue
        s = np.sort(g["first_bp"].to_numpy())
        p = pos.loc[on, "pos"].to_numpy()
        i = np.searchsorted(s, p)
        left = np.abs(p - s[np.clip(i - 1, 0, len(s) - 1)])
        right = np.abs(s[np.clip(i, 0, len(s) - 1)] - p)
        near[on] = np.minimum(left, right) <= flank
    return near


def read_genotypes(args):
    """
    Genotypes of the biallelic SNPs passing the QUAL and repeat filters.

    Returns
    -------
    pos : pandas.DataFrame
        chrom, pos per SNP.
    code : numpy.ndarray
        SNPs x samples; -1 not genotyped (or depth < --min-dp), 0 reference,
        1 heterozygous, 2 homozygous non-reference.
    samples : list of str
    """
    names = subprocess.run(
        [args.bcftools, "query", "-l", args.vcf],
        capture_output=True,
        text=True,
        check=True,
    ).stdout.split()
    samples = [os.path.basename(s).removesuffix(".bam") for s in names]
    cmd = [
        args.bcftools,
        "query",
        "-i",
        f'TYPE="snp" && N_ALT=1 && QUAL>={args.min_qual}',
        "-f",
        "%CHROM\t%POS[\t%GT\t%DP]\n",
    ]
    if args.exclude_bed:
        cmd += ["-T", "^" + args.exclude_bed]
    out = subprocess.run(
        cmd + [args.vcf], capture_output=True, text=True, check=True
    ).stdout
    cols = ["chrom", "pos"] + [f"{k}{i}" for i in range(len(names)) for k in "gd"]
    df = pd.read_csv(StringIO(out), sep="\t", names=cols, dtype={"chrom": str})
    code = np.full((len(df), len(samples)), -1, dtype=np.int8)
    gt_code = {"0/0": 0, "0/1": 1, "1/1": 2}
    for i in range(len(samples)):
        gt = df[f"g{i}"].astype(str).str.replace("|", "/", regex=False)
        c = gt.map(gt_code).fillna(-1).to_numpy(dtype=np.int8)
        dp = pd.to_numeric(df[f"d{i}"], errors="coerce").fillna(0).to_numpy()
        c[dp < args.min_dp] = -1
        code[:, i] = c
    return df[["chrom", "pos"]], code, samples


def informative(code, args):
    """Mask of SNPs that distinguish samples (see module docstring)."""
    n = code.shape[1]
    min_called = math.ceil(args.min_called_frac * n)
    max_nonref = max(1, math.floor(args.max_nonref_frac * n))
    called = (code >= 0).sum(axis=1)
    nonref = (code > 0).sum(axis=1)
    logger.info(
        "Informative SNPs: genotyped in >= %d of %d samples, non-reference in " "1-%d",
        min_called,
        n,
        max_nonref,
    )
    return (called >= min_called) & (nonref >= 1) & (nonref <= max_nonref)


def bin_table(pos, code, samples, bin_size):
    """Per sample and bin: genotyped, heterozygous and homozygous SNP counts."""
    rows = []
    bins = pos["pos"].to_numpy() // bin_size
    for j, s in enumerate(samples):
        t = pd.DataFrame(
            {
                "chrom": pos["chrom"].to_numpy(),
                "bin": bins,
                "called": code[:, j] >= 0,
                "het": code[:, j] == 1,
                "hom": code[:, j] == 2,
            }
        )
        g = t.groupby(["chrom", "bin"])[["called", "het", "hom"]].sum().reset_index()
        g.insert(0, "sample", s)
        rows.append(g)
    out = pd.concat(rows, ignore_index=True)
    called = out["called"].where(out["called"] > 0)
    out["frac_het"] = out["het"] / called
    out["frac_hom"] = out["hom"] / called
    out["start"] = out["bin"] * bin_size
    out["end"] = out["start"] + bin_size
    return out


def density_test(k, n, span, genome_size):
    """
    One-sided binomial test of the cluster's site density (see docstring).

    Returns
    -------
    tuple of float
        (density_fold, p); (nan, 1.0) when there are no sites to test.
    """
    if genome_size is None or n <= 2:
        return np.nan, 1.0
    frac = max(span, 1) / genome_size
    res = binomtest(k - 2, n - 2, frac, alternative="greater")
    return ((k - 2) / (n - 2)) / frac, res.pvalue


def cluster_tests(single, pos, code, samples, min_sites, genome_size=None):
    """
    Fisher's exact test of the SNPs and binomial test of the site density per
    cluster of single-mouse sites (see docstring). ``single`` holds the sites
    on the chromosomes of ``genome_size`` only.
    """
    clusters = (
        single.groupby(["sample", "chrom"])["first_bp"]
        .agg(single_mouse_sites="size", start="min", end="max")
        .reset_index()
    )
    clusters = clusters[clusters["single_mouse_sites"] >= min_sites]
    sample_sites = single.groupby("sample").size()
    rows = []
    chrom = pos["chrom"].to_numpy()
    p = pos["pos"].to_numpy()
    for c in clusters.itertuples():
        if c.sample not in samples:
            logger.warning("Sample %s has no genotypes in the VCF, skipped", c.sample)
            continue
        in_span = (chrom == c.chrom) & (p >= c.start) & (p <= c.end)
        j = samples.index(c.sample)
        mine = code[in_span, j]
        others = np.delete(code[in_span], j, axis=1)
        m_called = int((mine >= 0).sum())
        m_het = int((mine == 1).sum())
        m_hom = int((mine == 2).sum())
        o_called = int((others >= 0).sum())
        o_nonref = int((others > 0).sum())
        if m_called == 0 or o_called == 0:
            odds, pval = np.nan, 1.0
        else:
            res = fisher_exact(
                [
                    [m_het + m_hom, m_called - m_het - m_hom],
                    [o_nonref, o_called - o_nonref],
                ],
                alternative="greater",
            )
            odds, pval = res.statistic, res.pvalue
        n_sites = int(sample_sites[c.sample])
        fold, dens_p = density_test(
            c.single_mouse_sites, n_sites, c.end - c.start, genome_size
        )
        rows.append(
            {
                "sample": c.sample,
                "chrom": c.chrom,
                "start": c.start,
                "end": c.end,
                "span_mb": round((c.end - c.start) / 1e6, 2),
                "single_mouse_sites": c.single_mouse_sites,
                "snps": int(in_span.sum()),
                "sample_genotyped": m_called,
                "sample_frac_het": round(m_het / m_called, 3) if m_called else np.nan,
                "sample_frac_hom": round(m_hom / m_called, 3) if m_called else np.nan,
                "others_frac_nonref": (
                    round(o_nonref / o_called, 3) if o_called else np.nan
                ),
                "odds_ratio": round(odds, 2) if not np.isnan(odds) else np.nan,
                "p": pval,
                "sample_single_mouse_sites": n_sites,
                "density_fold": round(fold, 1) if not np.isnan(fold) else np.nan,
                "density_p": dens_p,
            }
        )
    out = pd.DataFrame(rows)
    if len(out):
        out.insert(out.columns.get_loc("p") + 1, "q", 0.0)
        out["q"] = multipletests(out["p"], method="fdr_bh")[1]
        out["density_q"] = multipletests(out["density_p"], method="fdr_bh")[1]
    return out


def main():
    logging.basicConfig(
        level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s"
    )
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    a = pd.read_excel(args.aggregated)
    all_sites = a.assign(chrom=a["seqname"].astype(str))[["chrom", "first_bp"]]

    pos, code, samples = read_genotypes(args)
    chroms = set(args.chroms) if args.chroms else set(pos["chrom"])
    genome_size = None
    if args.fai:
        fai = pd.read_csv(
            args.fai, sep="\t", header=None, usecols=[0, 1], dtype={0: str}
        )
        genome_size = int(fai.loc[fai[0].isin(chroms), 1].sum())
        logger.info(
            "Genome size for the density test: %d bp on %d chromosomes",
            genome_size,
            len(chroms),
        )
    logger.info("%d biallelic SNPs pass QUAL/repeat filters", len(pos))
    near = near_sites(pos, all_sites, args.site_flank)
    keep = informative(code, args) & ~near
    logger.info(
        "%d SNPs within %d bp of an insertion site dropped", near.sum(), args.site_flank
    )
    pos, code = pos[keep].reset_index(drop=True), code[keep]
    logger.info("%d informative SNPs", len(pos))

    bins = bin_table(pos, code, samples, args.bin_size)
    bins.to_csv(os.path.join(args.outdir, "snp_bins.tsv"), sep="\t", index=False)

    single = a[a["n_mice"] == 1].rename(columns={"Expt.ID": "sample"})
    single = single.assign(sample=single["sample"].astype(str))
    single = single.assign(chrom=single["seqname"].astype(str))[
        ["sample", "chrom", "first_bp", "n"]
    ]
    single.to_csv(
        os.path.join(args.outdir, "single_mouse_sites.tsv"), sep="\t", index=False
    )

    tests = cluster_tests(
        single[single["chrom"].isin(chroms)],
        pos,
        code,
        samples,
        args.min_sites,
        genome_size,
    )
    out = os.path.join(args.outdir, "cluster_tests.tsv")
    if len(tests):
        tests.to_csv(out, sep="\t", index=False)
        logger.info("%d clusters tested -> %s", len(tests), out)
    else:
        logger.info(
            "No sample has >= %d single-mouse sites on one chromosome; "
            "cluster_tests.tsv not written",
            args.min_sites,
        )


if __name__ == "__main__":
    sys.exit(main())
