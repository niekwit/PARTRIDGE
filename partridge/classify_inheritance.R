#!/usr/bin/env Rscript

# Classify candidate insertion sites as inherited, germline or somatic from
# every mouse's support for every site and, when the metadata has a
# "pedigree" sheet, from how the mice are related.
#
# Why: collect_insertions.R calls a site "multi" (inherited) when it is called
# in more than one sample, and calculate_vaf.R only looks at the samples with
# a call. A relative that carries an inherited insertion but has no call (low
# coverage, or reads at one LTR end only) is missed, so the site looks like a
# private, possibly somatic, insertion. Sharing alone also cannot say whether
# the mice sharing a site are related, nor whether a site seen in one mouse
# only could still be inherited.
#
# Per site and mouse (replicate samples of one mouse pooled):
#   n                molecules supporting the site: in a sample with a call
#                    the VAF numerator n of vaf.xlsx; in a sample without a
#                    call the site_support.py count (same read filters and
#                    UMI rule, junctions within a window of the site)
#   source_coverage  molecules spanning the edges of the site's source
#                    (source_coverage_per_sample.xlsx)
#   vaf              n / source_coverage, with the exact CI of calculate_vaf.R
#                    (stats::poisson.test)
#   status           "germline"      lower CI bound >= --germline-min-vaf:
#                                    the mouse carries a germline copy
#                    "not_germline"  upper CI bound < --germline-min-vaf: no
#                                    germline copy (no reads, index hopping,
#                                    or a somatic insertion)
#                    "undetermined"  the CI spans the threshold, or there is
#                                    no source coverage
# Inherited insertions have a VAF of about 0.5 (one copy) or 1 (two copies);
# reads hopped from other samples' libraries and somatic insertions give VAFs
# of a few percent. The default threshold, 0.1, lies between the two.
#
# Pedigree (optional sheet "pedigree" of the metadata, one row per mouse):
#   mouse  animal identifier, as in the "mouse" column of the sample sheet
#   sire, dam  the parents (optional; they need no row of their own and need
#          not be sequenced)
#   litter     optional litter identifier; mice of one litter count as full
#              siblings (one sire per litter is assumed)
#   sex        optional, M or F; checked against sire and dam
# Relations between two mice: parent-offspring, full siblings (same sire and
# dam, or same litter), half siblings (one shared parent), same family
# (connected through other parents or litters), unrelated, or unknown (no
# pedigree, or a mouse neither in it nor named as a sire or dam).
#
# Classes (inheritance_class), first match wins:
#   inherited (parent)        germline in a mouse and in one of its parents
#   inherited (family)        germline in two or more related mice
#   shared (unrelated)        germline in two or more mice, none related: an
#                             IAP variant segregating in the colony, or a
#                             recurrent artefact
#   shared                    germline in two or more mice whose relation
#                             is unknown (no pedigree, or a mouse neither
#                             in it nor named as a sire or dam)
#   germline (not in parents) germline in one mouse; both its parents were
#                             sequenced and lack it: a new insertion in a
#                             parent's germ cells or in the early embryo
#   inherited (strain segment) germline in one mouse, on a strain segment
#                             (rule 6, on_strain_segment)
#   germline (one carrier)    germline in one mouse only: inherited from a
#                             parent that was not sequenced, or new
#   recurrent (low VAF)       no mouse has a germline copy, and the site
#                             was called in two or more mice, each with a VAF
#                             below the threshold: a recurrent artefact, or
#                             an inherited insertion whose VAF is too low
#                             (e.g. a non-identical source)
#   somatic                   no mouse has a germline copy; called in one
#                             mouse, with a VAF below the threshold
#   undetermined              otherwise (e.g. no source coverage)
# For a site with a germline copy in one mouse, the siblings tested without a
# germline copy are counted: if the insertion came from one heterozygous
# parent, each full sibling inherited it with probability 1/2, so the chance
# that none of k siblings did is 0.5^k (p_missed_in_sibs). This is Mendelian
# arithmetic, not a statistical test; it is the evidence the pedigree gives
# against inheritance when the parents were not sequenced.
#
# Output (.xlsx):
#   sites          one row per site: carriers, statuses, relations, parents,
#                  siblings, inheritance_class and the evidence in words
#   mice           one row per site and mouse: n, source_coverage, vaf, CI,
#                  status, and whether the site was called in the mouse
#   kinship_check  one row per pair of sequenced mice: germline sites shared
#                  among the sites with a germline copy in two or more, but
#                  not all, mice, their Jaccard index (NA without such
#                  sites), and the pedigree relation.
#                  Related mice should share more; a pair that shares much
#                  more or less than its relation suggests points to a sample
#                  swap or a pedigree error
#   classes        the classes and the parameter values of the run
#
# Usage:
#   Rscript partridge/classify_inheritance.R \
#     --vaf results/vaf/vaf.xlsx \
#     --site-support results/inheritance/site_support.tsv \
#     --source-coverage results/vaf/source_coverage_per_sample.xlsx \
#     --metadata config/metadata.xlsx \
#     --output results/inheritance/inheritance.xlsx \
#     [--germline-min-vaf 0.1] [--conf-level 0.95]

suppressPackageStartupMessages({
  library(dplyr)
  library(openxlsx)
})

usage <- paste(
  "Usage: Rscript classify_inheritance.R [options]",
  "",
  "Required:",
  "  --vaf FILE              vaf.xlsx of calculate_vaf.R (the sites, their",
  "                          source and the samples with a call)",
  "  --site-support FILE     site_support.py output (molecules per site and",
  "                          sample)",
  "  --source-coverage FILE  source_coverage_per_sample.xlsx of",
  "                          cluster_source_coverage.R",
  "  --metadata FILE         metadata.xlsx: sample sheet (first sheet, with",
  "                          Expt.ID and mouse) and an optional sheet",
  "                          'pedigree' (mouse, sire, dam, litter, sex)",
  "  --output FILE           Output .xlsx",
  "",
  "Optional:",
  "  --germline-min-vaf X    A mouse carries a germline copy when the lower",
  "                          CI bound of its VAF is at least X, and none when",
  "                          the upper bound is below X (default: 0.1)",
  "  --conf-level X          Confidence level of the VAF interval (default:",
  "                          0.95)",
  "  --pedigree-sheet NAME   Metadata sheet with the pedigree (default:",
  "                          pedigree)",
  sep = "\n"
)

parse_args <- function(args) {
  if (length(args) > 0 && args[1] %in% c("-h", "--help")) {
    cat(usage, "\n")
    quit(save = "no", status = 0)
  }
  defaults <- list(
    germline_min_vaf = "0.1",
    conf_level = "0.95",
    pedigree_sheet = "pedigree"
  )
  required <- c("vaf", "site_support", "source_coverage", "metadata", "output")
  if (length(args) %% 2 != 0 || !all(startsWith(args[c(TRUE, FALSE)], "--"))) {
    stop("arguments must be given as --key value pairs\n\n", usage)
  }
  keys <- gsub("-", "_", sub("^--", "", args[c(TRUE, FALSE)]))
  unknown <- setdiff(keys, c(names(defaults), required))
  if (length(unknown) > 0) {
    stop(
      "unknown argument(s): ",
      paste0("--", gsub("_", "-", unknown), collapse = ", ")
    )
  }
  opts <- modifyList(defaults, as.list(setNames(args[c(FALSE, TRUE)], keys)))
  missing <- setdiff(required, names(opts))
  if (length(missing) > 0) {
    stop(
      "missing required argument(s): ",
      paste0("--", gsub("_", "-", missing), collapse = ", ")
    )
  }
  for (key in c("germline_min_vaf", "conf_level")) {
    opts[[key]] <- as.numeric(opts[[key]])
    if (is.na(opts[[key]]) || opts[[key]] <= 0 || opts[[key]] >= 1) {
      stop("--", gsub("_", "-", key), " must be a number between 0 and 1")
    }
  }
  opts
}

# Exact CI for the ratio n / source_coverage (as in calculate_vaf.R); NA
# without usable source coverage
vaf_ci <- function(n, source_coverage, conf_level) {
  if (
    is.na(n) ||
      is.na(source_coverage) ||
      !is.finite(source_coverage) ||
      source_coverage == 0
  ) {
    return(c(NA_real_, NA_real_))
  }
  poisson.test(
    c(n, source_coverage),
    T = c(1, 1),
    conf.level = conf_level
  )$conf.int[1:2]
}

# Text with surrounding whitespace removed; empty cells become NA
clean <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% c("", "NA")] <- NA
  x
}

# Pedigree --------------------------------------------------------------------

read_pedigree <- function(path, sheet, sample_mice) {
  if (!sheet %in% getSheetNames(path)) {
    message("No '", sheet, "' sheet in ", path, ": relations are unknown")
    return(NULL)
  }
  ped <- read.xlsx(path, sheet = sheet)
  if (!"mouse" %in% names(ped)) {
    stop("Pedigree sheet '", sheet, "' lacks a 'mouse' column")
  }
  for (col in c("mouse", "sire", "dam", "litter", "sex")) {
    ped[[col]] <- if (col %in% names(ped)) {
      clean(ped[[col]])
    } else {
      rep(NA_character_, nrow(ped))
    }
  }
  ped <- ped[, c("mouse", "sire", "dam", "litter", "sex")]
  if (anyNA(ped$mouse)) {
    stop("Pedigree sheet '", sheet, "' has rows without a mouse")
  }
  dup <- unique(ped$mouse[duplicated(ped$mouse)])
  if (length(dup) > 0) {
    stop(
      "Mice listed more than once in the pedigree: ",
      paste(dup, collapse = ", ")
    )
  }
  if (all(is.na(c(ped$sire, ped$dam, ped$litter)))) {
    warning(
      "The pedigree has no sire, dam or litter: every relation is 'unrelated'"
    )
  }
  self <- ped$mouse[
    (!is.na(ped$sire) & ped$sire == ped$mouse) |
      (!is.na(ped$dam) & ped$dam == ped$mouse)
  ]
  if (length(self) > 0) {
    stop(
      "Mice listed as their own parent: ",
      paste(unique(self), collapse = ", ")
    )
  }
  same <- ped$mouse[!is.na(ped$sire) & !is.na(ped$dam) & ped$sire == ped$dam]
  if (length(same) > 0) {
    stop("Mice with the same sire and dam: ", paste(same, collapse = ", "))
  }
  # parents need no row of their own
  parents <- setdiff(na.omit(c(ped$sire, ped$dam)), ped$mouse)
  if (length(parents) > 0) {
    ped <- rbind(
      ped,
      data.frame(
        mouse = parents,
        sire = NA_character_,
        dam = NA_character_,
        litter = NA_character_,
        sex = NA_character_
      )
    )
  }
  # sex, where given, must fit the parent role
  sex <- setNames(toupper(substr(ped$sex, 1, 1)), ped$mouse)
  bad_sire <- unique(na.omit(ped$sire[sex[ped$sire] %in% "F"]))
  bad_dam <- unique(na.omit(ped$dam[sex[ped$dam] %in% "M"]))
  if (length(bad_sire) + length(bad_dam) > 0) {
    stop(
      "Sex does not fit the parent role: ",
      paste(
        c(
          if (length(bad_sire))
            paste0("female sire(s) ", paste(bad_sire, collapse = ", ")),
          if (length(bad_dam))
            paste0("male dam(s) ", paste(bad_dam, collapse = ", "))
        ),
        collapse = "; "
      )
    )
  }
  # no mouse may be its own ancestor
  parent_list <- lapply(seq_len(nrow(ped)), function(i) {
    na.omit(c(ped$sire[i], ped$dam[i]))
  })
  names(parent_list) <- ped$mouse
  for (m in ped$mouse) {
    seen <- character(0)
    todo <- parent_list[[m]]
    while (length(todo) > 0) {
      if (m %in% todo) {
        stop("The pedigree has a cycle: ", m, " is its own ancestor")
      }
      seen <- c(seen, todo)
      todo <- setdiff(unlist(parent_list[todo]), seen)
    }
  }
  # one litter, one pair of parents
  for (l in unique(na.omit(ped$litter))) {
    in_litter <- ped[ped$litter %in% l, ]
    for (col in c("sire", "dam")) {
      if (length(unique(na.omit(in_litter[[col]]))) > 1) {
        stop("Litter ", l, " has more than one ", col)
      }
    }
  }
  missing <- setdiff(sample_mice, ped$mouse)
  if (length(missing) > 0) {
    warning(
      "Sequenced mice missing from the pedigree (relations unknown): ",
      paste(missing, collapse = ", ")
    )
  }
  ped$family <- families(ped)
  ped
}

# Family: connected component of mice linked by a parent or a shared litter
families <- function(ped) {
  label <- setNames(seq_len(nrow(ped)), ped$mouse)
  links <- rbind(
    data.frame(a = ped$mouse, b = ped$sire),
    data.frame(a = ped$mouse, b = ped$dam)
  )
  for (l in unique(na.omit(ped$litter))) {
    m <- ped$mouse[ped$litter %in% l]
    links <- rbind(links, data.frame(a = m, b = m[1]))
  }
  links <- links[!is.na(links$b), ]
  repeat {
    new <- label
    for (i in seq_len(nrow(links))) {
      low <- min(new[links$a[i]], new[links$b[i]])
      new[links$a[i]] <- low
      new[links$b[i]] <- low
    }
    if (identical(new, label)) {
      break
    }
    label <- new
  }
  as.integer(factor(label))
}

relation <- function(ped, a, b) {
  if (is.null(ped) || !a %in% ped$mouse || !b %in% ped$mouse) {
    return("unknown")
  }
  pa <- ped[match(a, ped$mouse), ]
  pb <- ped[match(b, ped$mouse), ]
  if (b %in% c(pa$sire, pa$dam) || a %in% c(pb$sire, pb$dam)) {
    return("parent-offspring")
  }
  both_parents <- !is.na(pa$sire) &&
    !is.na(pa$dam) &&
    pa$sire %in% pb$sire &&
    pa$dam %in% pb$dam
  if (both_parents || (!is.na(pa$litter) && pa$litter %in% pb$litter)) {
    return("full siblings")
  }
  if (
    (!is.na(pa$sire) && pa$sire %in% pb$sire) ||
      (!is.na(pa$dam) && pa$dam %in% pb$dam)
  ) {
    return("half siblings")
  }
  if (pa$family == pb$family) {
    return("same family")
  }
  "unrelated"
}

# Main ------------------------------------------------------------------------

opts <- parse_args(commandArgs(trailingOnly = TRUE))
g <- opts$germline_min_vaf

samples <- read.xlsx(opts$metadata, sheet = 1)
if (!all(c("Expt.ID", "mouse") %in% names(samples))) {
  stop("The first sheet of ", opts$metadata, " needs Expt.ID and mouse columns")
}
samples <- data.frame(
  Expt.ID = clean(samples$Expt.ID),
  mouse = clean(samples$mouse)
)
if (anyNA(samples$Expt.ID) || anyNA(samples$mouse)) {
  stop("Every sample in ", opts$metadata, " needs an Expt.ID and a mouse")
}
mice <- unique(samples$mouse)
ped <- read_pedigree(opts$metadata, opts$pedigree_sheet, mice)

vaf <- read.xlsx(opts$vaf)
if (!all(c("name", "strand", "Expt.ID", "n", "source") %in% names(vaf))) {
  stop(opts$vaf, " needs the columns name, strand, Expt.ID, n and source")
}
vaf$Expt.ID <- clean(vaf$Expt.ID)
# an empty sheet reads as logical columns, which cannot be joined
for (col in c("name", "strand", "source")) {
  vaf[[col]] <- as.character(vaf[[col]])
}
vaf$n <- as.numeric(vaf$n)
optional_logical <- function(col) {
  if (col %in% names(vaf)) as.logical(vaf[[col]]) else rep(NA, nrow(vaf))
}
vaf$on_strain_segment <- optional_logical("on_strain_segment")
vaf$source_identical <- optional_logical("source_identical")
vaf <- left_join(vaf, samples, by = "Expt.ID")

# one row per site; called_mice: mice in which collect_insertions.R called it
sites <- vaf |>
  group_by(name, strand) |>
  summarise(
    seqname = first(as.character(seqname)),
    first_bp = first(first_bp),
    source = first(source),
    source_identical = first(source_identical),
    on_strain_segment = any(on_strain_segment %in% TRUE),
    called_mice = list(sort(unique(mouse[n > 0 & !is.na(mouse)]))),
    .groups = "drop"
  )

support <- read.delim(
  opts$site_support,
  colClasses = c(
    name = "character",
    Expt.ID = "character",
    strand = "character"
  )
)
unknown <- setdiff(support$Expt.ID, samples$Expt.ID)
if (length(unknown) > 0) {
  stop(
    "Samples in the site support without metadata: ",
    paste(unknown, collapse = ", ")
  )
}
coverage <- read.xlsx(opts$source_coverage)
coverage$Expt.ID <- clean(coverage$Expt.ID)
coverage$source <- as.character(coverage$source)
coverage$coverage <- as.numeric(coverage$coverage)

# Molecules of a sample with a call: the VAF numerator of vaf.xlsx, which
# sums every junction of the site's cluster in collect_insertions.R (a
# single-linkage chain can reach beyond the window of site_support.py).
# Samples without a call keep the site_support.py count.
called_n <- vaf |>
  filter(n > 0) |>
  group_by(name, strand, Expt.ID) |>
  summarise(n_called = sum(n), .groups = "drop")

# per site and mouse; replicate samples of a mouse are pooled
per_mouse <- support |>
  inner_join(select(sites, name, strand, source), by = c("name", "strand")) |>
  left_join(called_n, by = c("name", "strand", "Expt.ID")) |>
  mutate(n = ifelse(is.na(n_called), n, n_called)) |>
  left_join(
    select(coverage, source, Expt.ID, coverage),
    by = c("source", "Expt.ID")
  ) |>
  left_join(samples, by = "Expt.ID") |>
  group_by(name, strand, mouse) |>
  summarise(
    samples = paste(sort(Expt.ID), collapse = ", "),
    n = sum(n),
    source_coverage = if (anyNA(coverage)) NA_real_ else sum(coverage),
    .groups = "drop"
  )
ci <- t(vapply(
  seq_len(nrow(per_mouse)),
  function(i)
    vaf_ci(per_mouse$n[i], per_mouse$source_coverage[i], opts$conf_level),
  numeric(2)
))
per_mouse <- per_mouse |>
  mutate(
    vaf = ifelse(
      is.finite(source_coverage) & source_coverage > 0,
      n / source_coverage,
      NA_real_
    ),
    vaf_ci_lower = ci[, 1],
    vaf_ci_upper = ci[, 2],
    status = case_when(
      vaf_ci_lower >= g ~ "germline",
      vaf_ci_upper < g ~ "not_germline",
      TRUE ~ "undetermined"
    )
  ) |>
  left_join(
    select(sites, name, strand, called_mice),
    by = c("name", "strand")
  ) |>
  mutate(
    # vapply stays logical when there are no rows (mapply gives a list)
    called = vapply(
      seq_along(mouse),
      function(i) mouse[i] %in% called_mice[[i]],
      logical(1)
    )
  ) |>
  select(-called_mice)

join_or_na <- function(x)
  if (length(x) == 0) NA_character_ else paste(x, collapse = ", ")

classify_site <- function(site, pm) {
  status <- setNames(pm$status, pm$mouse)
  carriers <- pm$mouse[pm$status == "germline"]
  called <- site$called_mice[[1]]
  out <- list(
    called_in = join_or_na(called),
    germline_mice = join_or_na(carriers),
    n_germline_mice = length(carriers),
    not_germline_mice = join_or_na(pm$mouse[pm$status == "not_germline"]),
    undetermined_mice = join_or_na(pm$mouse[pm$status == "undetermined"]),
    carrier_relations = NA_character_,
    parents = NA_character_,
    n_sibs_not_germline = NA_integer_,
    p_missed_in_sibs = NA_real_
  )
  evidence <- character(0)
  rel <- character(0)
  if (length(carriers) >= 2) {
    pairs <- combn(carriers, 2)
    rel <- apply(pairs, 2, function(p) relation(ped, p[1], p[2]))
    out$carrier_relations <- join_or_na(sort(unique(rel)))
  }
  hopped <- setdiff(called, carriers)
  if (length(carriers) > 0 && length(hopped) > 0) {
    evidence <- c(
      evidence,
      paste0(
        "called in ",
        paste(hopped, collapse = ", "),
        " without a germline VAF (index hopping or low coverage)"
      )
    )
  }
  both_parents_absent <- FALSE
  if (length(carriers) == 1 && !is.null(ped) && carriers %in% ped$mouse) {
    a <- carriers
    pa <- ped[match(a, ped$mouse), ]
    parent_text <- character(0)
    parent_status <- character(0)
    for (role in c("sire", "dam")) {
      p <- pa[[role]]
      s <- if (is.na(p)) {
        "unknown"
      } else if (p %in% names(status)) {
        status[[p]]
      } else {
        "not sequenced"
      }
      parent_status <- c(parent_status, s)
      parent_text <- c(
        parent_text,
        paste0(role, ": ", if (is.na(p)) s else paste0(p, " (", s, ")"))
      )
    }
    out$parents <- paste(parent_text, collapse = "; ")
    both_parents_absent <- all(parent_status == "not_germline")
    sibs <- setdiff(
      names(status)[vapply(
        names(status),
        function(b) relation(ped, a, b) == "full siblings",
        logical(1)
      )],
      a
    )
    k <- sum(status[sibs] == "not_germline")
    out$n_sibs_not_germline <- k
    if (k > 0) {
      out$p_missed_in_sibs <- 0.5^k
      evidence <- c(
        evidence,
        sprintf(
          "%d full sibling(s) without a germline copy (%.3g chance if from one heterozygous parent)",
          k,
          0.5^k
        )
      )
    }
  }
  if (site$on_strain_segment) {
    evidence <- c(evidence, "on a strain segment (rule 6)")
  }
  if (site$source_identical %in% FALSE) {
    evidence <- c(evidence, "source not identical: VAF can be too low")
  }
  out$inheritance_class <- if (length(carriers) >= 2) {
    if (any(rel == "parent-offspring")) {
      "inherited (parent)"
    } else if (
      any(rel %in% c("full siblings", "half siblings", "same family"))
    ) {
      "inherited (family)"
    } else if (length(rel) > 0 && all(rel == "unrelated")) {
      "shared (unrelated)"
    } else {
      "shared"
    }
  } else if (length(carriers) == 1) {
    if (both_parents_absent) {
      "germline (not in parents)"
    } else if (site$on_strain_segment) {
      "inherited (strain segment)"
    } else {
      "germline (one carrier)"
    }
  } else if (length(called) > 0 && all(status[called] %in% "not_germline")) {
    if (length(called) >= 2) "recurrent (low VAF)" else "somatic"
  } else {
    "undetermined"
  }
  out$evidence <- join_or_na(evidence)
  out
}

pm_split <- split(per_mouse, paste(per_mouse$name, per_mouse$strand))
classified <- lapply(seq_len(nrow(sites)), function(i) {
  pm <- pm_split[[paste(sites$name[i], sites$strand[i])]]
  if (is.null(pm)) {
    pm <- per_mouse[0, ]
  }
  as.data.frame(classify_site(sites[i, ], pm), stringsAsFactors = FALSE)
})
# typed columns, so that a run without sites still writes every column
class_columns <- data.frame(
  called_in = character(0),
  germline_mice = character(0),
  n_germline_mice = integer(0),
  not_germline_mice = character(0),
  undetermined_mice = character(0),
  carrier_relations = character(0),
  parents = character(0),
  n_sibs_not_germline = integer(0),
  p_missed_in_sibs = numeric(0),
  inheritance_class = character(0),
  evidence = character(0)
)
site_table <- sites |>
  select(-called_mice) |>
  bind_cols(bind_rows(c(list(class_columns), classified))) |>
  relocate(inheritance_class, .after = first_bp)

# Kinship check: pairwise sharing of germline copies at the sites with a
# germline copy in two or more, but not all, mice (sites in one mouse or in
# every mouse say nothing about how two mice are related)
# all mice of the sample sheet, so that every pair gets a row, also without sites
seq_mice <- sort(unique(mice))
germline <- per_mouse |>
  filter(status == "germline") |>
  group_by(name, strand) |>
  filter(n() >= 2, n() < length(seq_mice)) |>
  ungroup() |>
  mutate(site = paste(name, strand))
kinship <- if (length(seq_mice) >= 2) {
  carried <- split(germline$site, germline$mouse)
  pairs <- t(combn(seq_mice, 2))
  data.frame(mouse_a = pairs[, 1], mouse_b = pairs[, 2]) |>
    rowwise() |>
    mutate(
      relation = relation(ped, mouse_a, mouse_b),
      shared = length(intersect(carried[[mouse_a]], carried[[mouse_b]])),
      either = length(union(carried[[mouse_a]], carried[[mouse_b]])),
      jaccard = ifelse(either > 0, shared / either, NA_real_)
    ) |>
    ungroup() |>
    arrange(desc(jaccard))
} else {
  data.frame(
    mouse_a = character(0),
    mouse_b = character(0),
    relation = character(0),
    shared = integer(0),
    either = integer(0),
    jaccard = numeric(0)
  )
}

class_info <- data.frame(
  item = c(
    "inherited (parent)",
    "inherited (family)",
    "shared (unrelated)",
    "shared",
    "germline (not in parents)",
    "inherited (strain segment)",
    "germline (one carrier)",
    "recurrent (low VAF)",
    "somatic",
    "undetermined",
    "germline_min_vaf",
    "conf_level",
    "pedigree"
  ),
  description = c(
    "Germline copy in a mouse and in one of its parents.",
    "Germline copy in two or more related mice (siblings or same family).",
    "Germline copy in two or more mice that are not related: an IAP variant segregating in the colony, or a recurrent artefact.",
    "Germline copy in two or more mice whose relation is unknown: no pedigree, or a mouse neither in it nor named as a sire or dam.",
    "Germline copy in one mouse whose parents were both sequenced and lack it: a new insertion in a parent's germ cells or in the early embryo.",
    "Germline copy in one mouse, on a non-reference strain segment (rule 6): probably inherited with that segment.",
    "Germline copy in one mouse only: inherited from a parent that was not sequenced, or new. See p_missed_in_sibs.",
    "No mouse has a germline copy; called in two or more mice, each with a VAF whose upper CI bound is below germline_min_vaf: a recurrent artefact, or an inherited insertion whose VAF is too low (e.g. a non-identical source).",
    "No mouse has a germline copy; called in one mouse, with a VAF whose upper CI bound is below germline_min_vaf.",
    "Neither germline nor somatic could be decided (VAF CI spans germline_min_vaf, or no source coverage).",
    paste0(
      g,
      ": a mouse is germline when the lower CI bound of its VAF is at least this, not_germline when the upper bound is below it."
    ),
    as.character(opts$conf_level),
    if (is.null(ped)) {
      "none (relations unknown)"
    } else {
      sprintf(
        "sheet '%s': %d mice (%d sequenced), %d families",
        opts$pedigree_sheet,
        nrow(ped),
        sum(ped$mouse %in% mice),
        length(unique(ped$family))
      )
    }
  )
)

wb <- createWorkbook()
for (sheet in c("sites", "mice", "kinship_check", "classes")) {
  addWorksheet(wb, sheet)
}
writeData(wb, "sites", site_table)
writeData(wb, "mice", per_mouse)
writeData(wb, "kinship_check", kinship)
writeData(wb, "classes", class_info)
setColWidths(wb, "classes", cols = 1:2, widths = c(28, 120))
saveWorkbook(wb, opts$output, overwrite = TRUE)

counts <- table(site_table$inheritance_class)
message(
  "Classes: ",
  if (length(counts) == 0) {
    "none (no sites)"
  } else {
    paste0(names(counts), ": ", as.integer(counts), collapse = "; ")
  }
)
message("Wrote ", nrow(site_table), " site(s) to ", opts$output)
