# Plan: using pedigree data to separate inherited from somatic insertions

Status (2026-12-22): implemented in `partridge/site_support.py`,
`partridge/classify_inheritance.R` and the workflow rules `site_support` and
`classify_inheritance` (output `results/inheritance/`, docs in `docs/workflow/output.md`,
section Inheritance). The real relationship data (parents, litters) of the unpublished data
set are still to come; it has no sequenced parents, so the parent-based parts apply to later
data sets. Differences from the plan below:

- Phase 1 (pedigree sheet and checks): done as planned.
- Phase 2 (count by mouse in `collect_insertions.R`): not done. The classifier pools the
  replicate samples of a mouse itself; `n_mice` / `multi` are unchanged (S2 stays open).
- Phase 3 (every site in every sample): done, from the `isa.tsv` reads, with the read filters
  and UMI rule of `n`, but only junctions within `inheritance.window` bp of the site (`n` sums
  the whole single-linkage cluster, which can reach further). The counts were identical to `n`
  in all called samples of the unpublished data set; the classifier still takes `n` from
  `vaf.xlsx` for samples with a call and uses the window count only for samples without one.
- Phases 4 and 5 (power, germline call): replaced by one rule on the exact VAF CI of each
  mouse: `germline` when the lower bound is >= `germline_min_vaf` (0.1), `not_germline` when
  the upper bound is below it, `undetermined` otherwise. The upper bound already accounts for
  coverage, so no separately calibrated v_het is needed.
- Phase 6: done, with an extra class `recurrent (low VAF)` for sites called in several mice
  without a germline copy anywhere.
- Kinship check (section 5): sheet `kinship_check` (Jaccard of shared germline copies per
  pair of mice, with the pedigree relation); no Mantel test yet (vegan is not in the
  workflow environments).

## 1. How inherited sites are caught now

| Evidence | Where | Gap |
|---|---|---|
| Site found in more than one sample → `multi` / `n_mice > 1` | `scripts/collect_insertions.R` | Counts samples, not mice (S2 in `partridge_comments.md`); ignores whether the mice sharing a site are related. |
| Carrier test for shared sites (VAF ≥ `carrier_fraction` of the site's highest VAF, to discount index hopping) | `partridge/calculate_vaf.R` | Only for `multi` sites. A single-mouse site is never checked in the other samples' BAMs, so a relative with reads below the calling threshold goes unnoticed. |
| Rule 6: site on a strain segment | `partridge/strain_segments.py`, `partridge/flag_novel_insertions.py` | Each sample is tested on its own. |
| VAF of about 0.5 or 1 means germline | `results/vaf/vaf.xlsx` | Nothing calls a site germline from its VAF; it is only plotted. |
| Metadata | `config/metadata.xlsx`: `mouse`, `Expt.ID`, `genotype` | No relationships. |

## 2. What pedigree data can add

- **Parents sequenced (strongest case).** A site a parent carries is inherited. A site
  both parents lack, at a coverage deep enough to see one copy, is not inherited; the
  VAF then separates a new germline insertion (VAF about 0.5, from a parent's germ cells)
  from a somatic insertion in the child (low VAF).
- **Littermates only.** A site shared by siblings is inherited (mostly caught already, but
  the family adds a reason). A site found in only one sibling can still be inherited: a
  parent with one copy passes it to exactly one of k pups with probability k/2^k (50% for
  2 pups, 25% for 4). For those sites the VAF and rule 6 remain the deciding evidence.
- **Colony level.** How often inherited sites are carried by 2, 3, … of k siblings gives an
  estimate of how many inherited sites should be private to one sibling, i.e. the
  expected number of false "somatic" calls. This would be custom arithmetic (zero-truncated
  binomial), so it is an exploratory step and must be flagged as custom.
- **Sharing between unrelated families** points to an IAP variant present in the colony, or
  to a recurrent artefact. Either way the site is not somatic.

## 3. Metadata design

Recommended: an optional `pedigree` sheet in `metadata.xlsx`, one row per **mouse**,
modelled on the PLINK `.ped` format:

| mouse | sire | dam | sex | litter | sequenced |
|---|---|---|---|---|---|

- Parents that were not sequenced can still have a row, so siblings can be grouped
  through shared parents. `litter` is enough when the parents are unknown.
- Validation: every sample-sheet mouse appears in the pedigree; parent IDs exist; sires
  are male and dams female; no cycles.
- Families are derived as the connected groups of related mice.
- Without a `pedigree` sheet everything runs as it does now.

Alternative: `sire` / `dam` / `litter` columns in the sample sheet. That repeats the
values on every replicate row and cannot list parents that were not sequenced.

## 4. Implementation phases

1. **Pedigree loading and validation.** One reader for R and Python (or a small shared
   TSV export from a Snakemake `script:`), checks in `rules/common.smk`, and an example
   in `.test/config/metadata.xlsx`.
2. **Count by mouse (fixes S2).** Add `n_samples`, `n_mice` (distinct metadata `mouse`),
   `n_families` and a `sharing` column (`sample` / `mouse` (replicates only) / `family` /
   `colony`) to the aggregated and audit tables. Leave the `multi` / `mouse` audit columns
   unchanged for now: `collect_evidence`, `cluster_source_coverage`, `calculate_vaf` and
   the plots depend on them. S3 stays a separate refactor.
3. **Check every candidate site in every sample.** For each site that passed rules 1-5,
   count unique junction molecules in every BAM, reusing the clip-collecting code of
   `flag_novel_insertions.py`, with the same index-hopping test as `carrier_fraction`.
   Useful even without pedigree data: siblings and replicates get checked at sites they
   were not called at.
4. **Power for "relative does not carry".** A relative with source coverage C should show
   about v_het × C insertion molecules if it carries one copy. v_het is calibrated on the
   VAFs of inherited sites in the data itself, because numerator and denominator are
   counted differently (V2). P(0 molecules | carrier) from `ppois` (base R). An absent
   parent only counts when that probability is ≤ 0.05; otherwise the result is NA (not
   tested).
5. **VAF-based germline call.** A site is germline-like when the lower CI bound of its VAF
   is above a threshold set from the carrier VAFs of inherited sites (a low percentile,
   configurable). Sites with `source_identical` FALSE are only reported, not called: their
   VAF can be too low.
6. **Combined classification.** New rule and script `classify_inheritance`, after
   `calculate_vaf`. Inputs: `flagged_insertions.xlsx`, `vaf.xlsx`, the per-site counts of
   phase 3, `source_coverage_per_sample.xlsx` and the pedigree. Output:
   `results/inheritance/inheritance.xlsx`, one class per site plus the evidence behind it.
   Like rule 6 it does not change `possible_novel_insertion`; plots and the somatic count
   filter on the new class.

   | Evidence (first match wins) | Class |
   |---|---|
   | A sequenced parent carries it | inherited (parent) |
   | Another mouse in the family carries it | inherited (family) |
   | Unrelated mice carry it | colony variant / recurrent |
   | `on_strain_segment` | probably inherited (strain segment) |
   | VAF germline-like | germline: new insertion, or from a parent not sequenced |
   | Parents tested and absent, low VAF | somatic (strong) |
   | Low VAF, no relative carries it, not on a segment | somatic candidate |

7. **Docs and tests.**
   - Docs: `docs/analysis/validation.md`, `docs/workflow/output.md`,
     `docs/workflow/setup.md`.
   - Tests: a small simulated pedigree on the test data (a parent carrier, a sibling
     carrier, an absent parent); compare the classes against the current calls on the
     unpublished data set (sibling structure only); the Loughran sites as somatic
     positive controls.

Suggested order: phases 2, 3 and 5 first (useful on the current data without
pedigree data), then 1, 4 and 6.

## 5. Checking the pedigree itself

### Not SNP-based relatedness (somalier, KING)

somalier (Pedersen et al. 2020, doi:10.1186/s13073-020-00761-2) genotypes each BAM at a
list of common, highly variable SNPs, computes relatedness for every pair of samples
(IBS0, IBS2) and compares it with a `.ped` file. It fits PARTRIDGE data poorly:

- **Few usable bases.** The probes pull down LTRs. SNPs inside LTRs are paralogue noise
  (`strain_segments.py` already drops SNPs in repeats). What is left is the unique flank
  next to each LTR, at most a few hundred bp (insert size minus the LTR part), plus thin
  off-target background: a few SNPs per Mb, enough to find large strain blocks (rule 6),
  not for relatedness.
- **Few informative SNPs.** In an inbred colony nearly every SNP is a fixed difference from
  the reference or absent. Only segments still segregating in the colony differ between
  mice (`strain_segments.py` keeps only those, `max_nonref_frac`).
- **The model does not hold.** Relatedness estimators assume an outbred population with
  known allele frequencies; inbred mice break that. There is also no mouse sites file.

### Use inherited insertions as the markers

The inherited (`multi`) insertions are what the capture is designed for: deep coverage,
and in carriers a VAF of about 0.5 or 1, so near-binary genetic markers. Only those carried
by some mice but not all are informative.

- **Littermates only.** Pairwise overlap of the mice's inherited insertions (Jaccard
  distance, vegan::vegdist), compared with the kinship the pedigree predicts
  (kinship2::kinship; Sinnwell et al. 2014, doi:10.1159/000363105) with a Mantel test
  (vegan::mantel; doi:10.32614/CRAN.package.vegan). A mouse whose sharing profile matches
  another litter better than its own points to a sample swap or a pedigree error.
- **Parents sequenced.** Counts per trio: a child's inherited insertion must be in at
  least one parent; an insertion a parent carries on both copies (VAF about 1) must be in
  every child. A swapped sample gives many violations. With zygosity called from the VAF,
  these could go into a VCF for `bcftools +mendelian2`, but only presence/absence is
  reliable: zygosity from the VAF is noisy.
- **Strain segments as extra markers.** The per-sample SNP blocks (`snp_bins.tsv`) are
  shared segments that siblings partly share; add them to the same sharing matrix.
- **Optional genotype check.** If the knockout line was made in 129 ES cells, the block of
  129 SNPs around the targeted gene should follow the `genotype` column: reference in WT,
  about half non-reference in het, non-reference in KO.

Caveats:

- Keep checking and classifying apart: the markers are the shared sites; what the pedigree
  then helps classify are the sites seen in one mouse only. Those must stay out of the
  marker set.
- Power depends on how many markers segregate. In a nearly fully inbred colony there may be
  only tens: enough to catch swaps between litters, not to tell full siblings from
  half-siblings. Quick check: count the `multi` sites carried by only some of the mice, and
  the segregating SNPs per sample in `snp_bins.tsv`.

## 6. Open questions

1. Which mice of the unpublished data set are littermates, and who are their parents
   (sequenced or not)?
2. Will later data sets include parents, and which tissue? Parental germline mosaicism can
   show up as a low VAF in parental tissue.
3. Pedigree sheet or extra sample-sheet columns (recommended: sheet)?
4. Order of work (suggested: phases 2, 3, 5 first).
