# Estimate the variant allele frequency (VAF) of validated novel IAP
# insertions by normalising insertion support to source-locus coverage
# (README step 6).
#
# VAF = n / source_coverage, where
#   n               = unique UMIs supporting the insertion junctions
#                     (isa_hmmer2_out.xlsx, step 3)
#   source_coverage = unique UMIs spanning the source IAP's junctions
#                     (isa.audit.source_coverage.xlsx, step 6)
# The source copy is fixed (homozygous) in inbred strains and is captured with
# the same efficiency as the sequence-identical novel copy, so the ratio
# estimates the fraction of alleles carrying the insertion.
#
# Rows are selected by the "vaf_site" column of cluster_source_coverage.R
# (validated insertions, and with --include-multi the inherited "multi"
# insertions, one row per sample), or by "classification" in older files
# without it. For "multi" insertions, n_mice > 1: these germline insertions
# should have a VAF of about 0.5 (heterozygous) or 1 (homozygous) in the
# samples that carry them and 0 in the others, a check on the estimate.
#
# The confidence interval is the exact conditional CI for the ratio of two
# Poisson counts from stats::poisson.test (Clopper-Pearson interval on
# n / (n + source_coverage), transformed to the ratio scale).
#
# Carriers of inherited sites: on a patterned flow cell a few reads of a
# library are assigned to other samples (index hopping), so a sample can have
# 2-5 molecules of an insertion it does not carry and count towards n_mice.
# A sample counts as a carrier ("carrier" TRUE) when its VAF is at least
# --carrier-fraction (default 0.05) of the highest VAF of the site; n_carriers
# is the number of carriers per site. An inherited site with one carrier
# ("single_carrier" TRUE) was probably called "multi" because of hopped reads
# and is a private insertion of that sample, to review with the candidates.
# Single-mouse sites are carriers in their own sample.
#
# Source match: the VAF assumes that the insertion is captured as efficiently
# as its source, which holds when the source is an identical copy.
# "source_identical" is TRUE when the BLAT identity of the insertion's LTR
# ends to both LTRs of its source (source_identity of rule 5, the lower of
# the two) is at least --identical-min (default 100). A non-identical source
# (a related element, e.g. from a non-reference strain) can be captured less
# efficiently, and the VAF can then be much too low. Tables without
# source_identity (from before it was added) get NA: best_hit_identity
# belongs to the best single BLAT hit, which is often another element.
#
# Sites are identified by name and strand: opposite-strand sites at the same
# position share a name. Tables without strand use the name alone.
#
# Usage:
#   Rscript partridge/calculate_vaf.R \
#     --insertions test_data/isa_hmmer2_out.xlsx \
#     --source-coverage test_data/isa.audit.source_coverage.xlsx \
#     --output test_data/isa.vaf.xlsx [--conf-level 0.95] \
#     [--carrier-fraction 0.05] [--identical-min 100]

suppressPackageStartupMessages({
  library(dplyr)
  library(openxlsx)
})

parse_args <- function(args) {
  defaults <- list(
    conf_level = "0.95",
    carrier_fraction = "0.05",
    identical_min = "100"
  )
  required <- c("insertions", "source_coverage", "output")
  if (length(args) %% 2 != 0 || !all(startsWith(args[c(TRUE, FALSE)], "--"))) {
    stop("arguments must be given as --key value pairs")
  }
  keys <- gsub("-", "_", sub("^--", "", args[c(TRUE, FALSE)]))
  opts <- modifyList(defaults, as.list(setNames(args[c(FALSE, TRUE)], keys)))
  missing <- setdiff(required, names(opts))
  if (length(missing) > 0) {
    stop(
      "missing required argument(s): ",
      paste0("--", gsub("_", "-", missing), collapse = ", ")
    )
  }
  for (key in c("conf_level", "carrier_fraction", "identical_min")) {
    opts[[key]] <- as.numeric(opts[[key]])
    if (is.na(opts[[key]])) {
      stop("--", gsub("_", "-", key), " must be a number")
    }
  }
  if (opts$carrier_fraction < 0 || opts$carrier_fraction > 1) {
    stop("--carrier-fraction must be between 0 and 1")
  }
  opts
}

# Exact CI for the ratio n / source_coverage; NA when there is no usable
# source coverage
vaf_ci <- function(n, source_coverage, conf_level) {
  if (is.na(n) || is.na(source_coverage) || !is.finite(source_coverage)) {
    return(c(NA_real_, NA_real_))
  }
  if (source_coverage == 0) {
    return(c(NA_real_, NA_real_))
  }
  poisson.test(
    c(n, source_coverage),
    T = c(1, 1),
    conf.level = conf_level
  )$conf.int[1:2]
}

opts <- parse_args(commandArgs(trailingOnly = TRUE))

insertions <- read.xlsx(opts$insertions)

# In the audit file "mouse" holds the Expt.ID; "multi" rows are placeholders
# (source_coverage = Inf) that cluster_source_coverage.R expands into one
# row per sample
audit <- read.xlsx(opts$source_coverage)
selected <- if ("vaf_site" %in% names(audit)) {
  as.logical(audit$vaf_site)
} else {
  as.logical(audit$classification)
}
audit <- audit[selected %in% TRUE & audit$mouse != "multi", , drop = FALSE] |>
  rename(Expt.ID = mouse)

# a site is its name and, where both tables have it, its strand
site_key <- if ("strand" %in% names(audit) && "strand" %in% names(insertions)) {
  c("name", "strand")
} else {
  "name"
}
# genotype per sample (collect_insertions.R), for the VAF plot
genotypes <- if ("genotype" %in% names(insertions)) {
  insertions |>
    distinct(Expt.ID, genotype) |>
    distinct(Expt.ID, .keep_all = TRUE)
} else {
  NULL
}
insertions <- insertions |>
  select(all_of(c(site_key, "Expt.ID", "n", "score")))

# Samples without a call at an insertion (possible for expanded "multi"
# insertions) have no supporting reads, so n = 0
vaf <- audit |>
  left_join(insertions, by = c(site_key, "Expt.ID")) |>
  mutate(
    n = coalesce(n, 0),
    source_coverage = as.numeric(source_coverage),
    vaf = ifelse(
      is.finite(source_coverage) & source_coverage > 0,
      n / source_coverage,
      NA_real_
    )
  )

if (!is.null(genotypes) && !"genotype" %in% names(vaf)) {
  vaf <- left_join(vaf, genotypes, by = "Expt.ID")
}

# vapply keeps two columns when there are no rows (mapply would not)
ci <- t(vapply(
  seq_len(nrow(vaf)),
  function(i) vaf_ci(vaf$n[i], vaf$source_coverage[i], opts$conf_level),
  numeric(2)
))
vaf$vaf_ci_lower <- ci[, 1]
vaf$vaf_ci_upper <- ci[, 2]

# Inherited: found in several samples (n_mice from collect_insertions.R)
inherited <- if ("n_mice" %in% names(vaf)) {
  (as.numeric(vaf$n_mice) > 1) %in% TRUE
} else {
  rep(FALSE, nrow(vaf))
}

# Carriers: VAF of at least carrier_fraction of the site's highest VAF.
# Samples without reads are not carriers. Samples with reads but without a
# VAF (no source coverage), or at a site without any VAF, cannot be judged:
# carrier is NA, and they count towards n_carriers so that missing coverage
# does not make a site single_carrier
vaf <- vaf |>
  group_by(across(all_of(site_key))) |>
  mutate(
    site_max_vaf = if (any(!is.na(vaf))) max(vaf, na.rm = TRUE) else NA_real_,
    carrier = case_when(
      n == 0 ~ FALSE,
      is.na(vaf) | is.na(site_max_vaf) ~ NA,
      TRUE ~ vaf >= opts$carrier_fraction * site_max_vaf
    ),
    n_carriers = sum(!carrier %in% FALSE)
  ) |>
  ungroup()
vaf$single_carrier <- inherited & vaf$n_carriers == 1
vaf$source_identical <- if ("source_identity" %in% names(vaf)) {
  as.numeric(vaf$source_identity) >= opts$identical_min
} else {
  message(
    "No source_identity column (rule 5 of an older flag_novel_insertions.py):",
    " source_identical set to NA"
  )
  NA
}

hopped <- vaf[inherited & vaf$n > 0 & vaf$carrier %in% FALSE, ]
if (nrow(hopped) > 0) {
  message(
    nrow(hopped),
    " inherited site/sample row(s) with reads below ",
    opts$carrier_fraction,
    " of the site's highest VAF (probably index hopping): not carriers"
  )
}
single <- vaf |> filter(single_carrier, !carrier %in% FALSE)
if (nrow(single) > 0) {
  message(
    nrow(single),
    " inherited site(s) with one carrier (review as private insertions): ",
    paste0(single$name, " (", single$Expt.ID, ")", collapse = ", ")
  )
}

no_coverage <- sum(is.na(vaf$vaf))
if (no_coverage > 0) {
  warning(
    no_coverage,
    " insertion/sample row(s) have missing or zero source coverage; ",
    "VAF set to NA"
  )
}

write.xlsx(vaf, opts$output)
message("Wrote ", nrow(vaf), " row(s) to ", opts$output)
