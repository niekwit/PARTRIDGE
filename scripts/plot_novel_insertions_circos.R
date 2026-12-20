#!/usr/bin/env Rscript

# One circos plot per sample of the somatic insertion sites that
# flag_novel_insertions.py flagged as possible novel insertions (rules 1-5
# evaluated and passed), with one row of plots per genotype. Sites are drawn
# on the primary chromosomes (autosomes and X) and coloured by strand. With
# --apply-rule6 TRUE (default), sites that fail rule 6, marked
# "on_strain_segment" (in a cluster on a non-reference strain segment of
# their sample, probably inherited), are left out.
#
# The source element of each site (column "source", the top-ranked LTR pair
# of rule 5) is drawn as a triangle in the inner half of the site track and
# linked to its site. The link is solid when the source is the only candidate
# ("source_unique") and dashed when it is one of several, which are not drawn
# (see "source_candidates"). Y is drawn only when a source lies on it. Tables
# without a "source" column give plots without sources.
#
# Input:
#   --flagged-xlsx  flag_novel_insertions.py output (sheet "insertions"). Its
#                   "mouse" column holds the Expt.ID of the sample with the
#                   site, or "multi" for sites in several samples (skipped).
#   --metadata      metadata xlsx with Expt.ID, mouse and genotype columns.
#                   Every sample in it gets a plot, also those without sites.
#   --fai           FASTA index of the genome (chromosome sizes)
#
# Based on circos_novel_insertions.R by a lab member.

suppressMessages({
  library(circlize)
  library(openxlsx)
})

usage <- paste(
  "Usage: Rscript plot_novel_insertions_circos.R [options]",
  "",
  "Required:",
  "  --flagged-xlsx FILE     flag_novel_insertions.py output",
  "  --metadata FILE         Metadata xlsx with Expt.ID, mouse and genotype",
  "  --fai FILE              FASTA index (.fai) of the genome",
  "  --output FILE           Output PDF",
  "",
  "Optional:",
  "  --genotype-column NAME  Metadata column with the genotype (default:",
  "                          genotype)",
  "  --reference-genotype G  Genotype drawn in the first row, if present",
  "                          (default: WT)",
  "  --apply-rule6 TRUE|FALSE",
  "                          Leave out sites that fail rule 6 (marked",
  "                          on_strain_segment) (default: TRUE)",
  sep = "\n"
)

parse_args <- function(argv) {
  opts <- list(
    genotype_column = "genotype",
    reference_genotype = "WT",
    apply_rule6 = "TRUE"
  )
  keys <- c(
    "--flagged-xlsx",
    "--metadata",
    "--fai",
    "--output",
    "--genotype-column",
    "--reference-genotype",
    "--apply-rule6"
  )
  i <- 1
  while (i <= length(argv)) {
    key <- argv[i]
    if (key %in% c("-h", "--help")) {
      cat(usage, "\n")
      quit(status = 0)
    }
    if (!key %in% keys) {
      stop(sprintf("Unknown argument: %s\n\n%s", key, usage), call. = FALSE)
    }
    if (i == length(argv) || startsWith(argv[i + 1], "--")) {
      stop(sprintf("%s requires a value", key), call. = FALSE)
    }
    opts[[gsub("-", "_", sub("^--", "", key))]] <- argv[i + 1]
    i <- i + 2
  }
  missing <- setdiff(
    c("flagged_xlsx", "metadata", "fai", "output"),
    names(opts)
  )
  if (length(missing) > 0) {
    stop(
      sprintf(
        "Missing required argument(s): %s\n\n%s",
        paste0("--", gsub("_", "-", missing), collapse = ", "),
        usage
      ),
      call. = FALSE
    )
  }
  opts$apply_rule6 <- as.logical(opts$apply_rule6)
  if (is.na(opts$apply_rule6)) {
    stop("--apply-rule6 must be TRUE or FALSE", call. = FALSE)
  }
  opts
}

opts <- parse_args(commandArgs(trailingOnly = TRUE))

## Chromosomes -------------------------------------------------------------
# Primary autosomes and X, named with or without "chr" as in the genome
fai <- read.table(
  opts$fai,
  sep = "\t",
  col.names = c("seqname", "length", "offset", "linebases", "linewidth"),
  colClasses = c("character", "numeric", "NULL", "NULL", "NULL")
)
bare <- sub("^chr", "", fai$seqname)
chrom_sizes <- fai[grepl("^([0-9]+|X|Y)$", bare), ]
bare <- sub("^chr", "", chrom_sizes$seqname)
# 1..n, X, Y
chrom_sizes <- chrom_sizes[
  order(bare == "Y", bare == "X", suppressWarnings(as.integer(bare))),
]
if (!any(grepl("^([0-9]+|X)$", sub("^chr", "", chrom_sizes$seqname)))) {
  stop(sprintf("No primary chromosomes found in %s", opts$fai), call. = FALSE)
}
# sites are drawn on the autosomes and X; Y is added below if a source lies
# on it
chrom_levels <- chrom_sizes$seqname[
  sub("^chr", "", chrom_sizes$seqname) != "Y"
]

## Insertion sites ---------------------------------------------------------
flagged <- read.xlsx(opts$flagged_xlsx, sheet = "insertions")
needed <- c(
  "seqname",
  "first_bp",
  "strand",
  "mouse",
  "possible_novel_insertion",
  "rules_not_evaluated"
)
missing <- setdiff(needed, names(flagged))
if (length(missing) > 0) {
  stop(
    sprintf(
      "Column(s) missing from %s: %s",
      opts$flagged_xlsx,
      paste(missing, collapse = ", ")
    ),
    call. = FALSE
  )
}
flagged$seqname <- as.character(flagged$seqname)
flagged$mouse <- trimws(as.character(flagged$mouse))

# Somatic sites that passed rules 1-5; a site with a rule left unevaluated
# (e.g. rule 2 without a repeat annotation) has not passed them all
passed <- subset(
  flagged,
  mouse != "multi" &
    as.logical(possible_novel_insertion) %in% TRUE &
    (is.na(rules_not_evaluated) | rules_not_evaluated == "")
)
if (opts$apply_rule6) {
  if (!"on_strain_segment" %in% names(passed)) {
    stop(
      sprintf(
        "--apply-rule6 TRUE needs column on_strain_segment in %s",
        opts$flagged_xlsx
      ),
      call. = FALSE
    )
  }
  on_segment <- as.logical(passed$on_strain_segment) %in% TRUE
  message(sprintf(
    "%d site(s) fail rule 6 (on a strain segment) and are not drawn",
    sum(on_segment)
  ))
  passed <- passed[!on_segment, ]
}
off_chrom <- sum(!passed$seqname %in% chrom_levels)
if (off_chrom > 0) {
  message(sprintf(
    "%d passing site(s) not on %s are not drawn",
    off_chrom,
    paste(chrom_levels, collapse = ",")
  ))
}
passed <- passed[passed$seqname %in% chrom_levels, ]
message(sprintf("%d passing site(s) drawn", nrow(passed)))

## Source elements ---------------------------------------------------------
# "source" is chrom:start-end (1-based, both LTRs); drawn at its midpoint
has_sources <- "source" %in% names(passed)
if (!has_sources) {
  message("No 'source' column: source elements are not drawn")
  passed$source <- rep(NA_character_, nrow(passed))
}
src <- regmatches(
  passed$source,
  regexec("^(.+):([0-9]+)-([0-9]+)$", passed$source)
)
passed$source_chrom <- vapply(
  src,
  function(m) if (length(m) == 4) m[2] else NA_character_,
  character(1)
)
passed$source_pos <- vapply(
  src,
  function(m) {
    if (length(m) == 4) (as.numeric(m[3]) + as.numeric(m[4])) / 2 else NA_real_
  },
  numeric(1)
)
passed$source_unique <- if ("source_unique" %in% names(passed)) {
  as.logical(passed$source_unique) %in% TRUE
} else {
  rep(FALSE, nrow(passed))
}
if (
  any(
    passed$source_chrom %in%
      chrom_sizes$seqname[
        sub("^chr", "", chrom_sizes$seqname) == "Y"
      ]
  )
) {
  chrom_levels <- c(
    chrom_levels,
    chrom_sizes$seqname[sub("^chr", "", chrom_sizes$seqname) == "Y"]
  )
}
chrom_sizes <- chrom_sizes[match(chrom_levels, chrom_sizes$seqname), ]
off_source <- !is.na(passed$source_chrom) &
  !passed$source_chrom %in% chrom_levels
if (any(off_source)) {
  message(sprintf(
    "%d source(s) not on a primary chromosome are not drawn: %s",
    sum(off_source),
    paste(passed$source[off_source], collapse = ", ")
  ))
}
passed$source_drawn <- passed$source_chrom %in% chrom_levels
if (has_sources) {
  message(sprintf(
    "%d source(s) drawn, %d of them the only candidate",
    sum(passed$source_drawn),
    sum(passed$source_drawn & passed$source_unique)
  ))
}

## Metadata ----------------------------------------------------------------
edf <- read.xlsx(opts$metadata)
missing <- setdiff(c("Expt.ID", "mouse", opts$genotype_column), names(edf))
if (length(missing) > 0) {
  stop(
    sprintf(
      "Column(s) missing from metadata %s: %s",
      opts$metadata,
      paste(missing, collapse = ", ")
    ),
    call. = FALSE
  )
}
edf$Expt.ID <- trimws(as.character(edf$Expt.ID))
edf$mouse <- as.character(edf$mouse)
edf$genotype <- as.character(edf[[opts$genotype_column]])
if (any(is.na(edf$genotype) | edf$genotype == "")) {
  stop(
    sprintf(
      "Metadata %s has rows with an empty '%s'",
      opts$metadata,
      opts$genotype_column
    ),
    call. = FALSE
  )
}
unknown <- setdiff(passed$mouse, edf$Expt.ID)
if (length(unknown) > 0) {
  stop(
    sprintf(
      "Sample(s) with passing sites but no metadata row: %s",
      paste(unknown, collapse = ", ")
    ),
    call. = FALSE
  )
}

# Panel title: the mouse, with the Expt.ID when it differs
edf$label <- ifelse(
  edf$mouse == edf$Expt.ID,
  edf$mouse,
  paste0(edf$mouse, " (", edf$Expt.ID, ")")
)

# Row order: reference genotype first, the others in metadata order
genotype_levels <- unique(edf$genotype)
genotype_levels <- c(
  intersect(opts$reference_genotype, genotype_levels),
  setdiff(genotype_levels, opts$reference_genotype)
)
samples_by_geno <- lapply(genotype_levels, function(g) {
  e <- edf[edf$genotype == g, ]
  e$Expt.ID[order(e$label)]
})
names(samples_by_geno) <- genotype_levels

n_rows <- length(genotype_levels)
n_cols <- max(lengths(samples_by_geno))

## Plot --------------------------------------------------------------------
chr_factor <- factor(chrom_levels, levels = chrom_levels)
xlim_mat <- cbind(rep(0, length(chrom_levels)), chrom_sizes$length)

strand_col <- c("+" = "#2c7fb8", "-" = "#d7301f")
source_col <- "grey25"
link_alpha <- 0.6

chr_col <- setNames(
  colorRampPalette(c(
    "#5c1a00",
    "#a52a2a",
    "#d7301f",
    "#fc8d59",
    "#fdbb84",
    "#fee08b",
    "#d9ef8b",
    "#66bd63",
    "#1a9850",
    "#238b8b",
    "#2166ac",
    "#4d4d9a",
    "#762a83",
    "#c51b7d",
    "#f768a1"
  ))(length(chrom_levels)),
  chrom_levels
)

draw_sample_circos <- function(sample_id) {
  d <- passed[passed$mouse == sample_id, ]

  par(mar = c(1, 1, 3, 1))
  circos.clear()
  circos.par(
    start.degree = 90,
    gap.degree = 2,
    cell.padding = c(0, 0, 0, 0),
    track.margin = c(0, 0),
    canvas.xlim = c(-1.15, 1.15),
    canvas.ylim = c(-1.15, 1.15)
  )
  circos.initialize(sectors = chr_factor, xlim = xlim_mat)

  # chromosome name track (outermost)
  circos.track(
    sectors = chr_factor,
    ylim = c(0, 1),
    track.height = 0.06,
    panel.fun = function(x, y) {
      circos.text(
        CELL_META$xcenter,
        0.5,
        sub("^chr", "", CELL_META$sector.index),
        cex = 0.75,
        font = 2,
        niceFacing = TRUE
      )
    },
    bg.border = NA
  )

  # ideogram bar track
  circos.track(
    sectors = chr_factor,
    ylim = c(0, 1),
    track.height = 0.08,
    panel.fun = function(x, y) {
      chr <- CELL_META$sector.index
      circos.rect(
        CELL_META$xlim[1],
        0,
        CELL_META$xlim[2],
        1,
        col = chr_col[chr],
        border = NA
      )
    },
    bg.border = NA
  )

  # insertion sites (outer half), coloured by strand, and their source
  # elements (inner half)
  ds <- d[d$source_drawn, ]
  circos.track(
    sectors = chr_factor,
    ylim = c(0, 1),
    track.height = 0.18,
    panel.fun = function(x, y) {
      chr <- CELL_META$sector.index
      sub <- d[d$seqname == chr, ]
      if (nrow(sub) > 0) {
        circos.points(
          sub$first_bp,
          rep(0.72, nrow(sub)),
          pch = 19,
          cex = 1,
          col = strand_col[sub$strand]
        )
      }
      s <- ds[ds$source_chrom == chr, ]
      if (nrow(s) > 0) {
        circos.points(
          s$source_pos,
          rep(0.28, nrow(s)),
          pch = 17,
          cex = 0.8,
          col = source_col
        )
      }
    },
    bg.border = NA
  )

  # source -> site links, in the site's strand colour; dashed when the source
  # is one of several candidates
  for (i in seq_len(nrow(ds))) {
    circos.link(
      ds$source_chrom[i],
      ds$source_pos[i],
      ds$seqname[i],
      ds$first_bp[i],
      col = adjustcolor(strand_col[ds$strand[i]], alpha.f = link_alpha),
      lwd = 1.2,
      lty = if (ds$source_unique[i]) 1 else 2,
      directional = 1,
      arr.length = 0.12,
      arr.width = 0.08
    )
  }
  circos.clear()

  title(
    paste0(
      edf$label[edf$Expt.ID == sample_id],
      "\nn = ",
      nrow(d),
      if (has_sources && nrow(d) > 0) {
        sprintf(
          " (%d with a unique source)",
          sum(ds$source_unique)
        )
      }
    ),
    cex.main = 1.1,
    line = 1
  )
}

dir.create(dirname(opts$output), showWarnings = FALSE, recursive = TRUE)
# at least 11 in wide, so the main title and the legend fit with one or two
# sample columns; the legend takes two rows with sources
pdf(
  opts$output,
  width = max(3 * (n_cols + 0.45), 11),
  height = 3.8 * n_rows + 1
)
par(oma = c(if (has_sources) 4.5 else 3, 1, 3, 1))
layout(
  matrix(seq_len(n_rows * (n_cols + 1)), nrow = n_rows, byrow = TRUE),
  widths = c(0.45, rep(1, n_cols))
)

for (g in genotype_levels) {
  par(mar = c(1, 1, 3, 1))
  plot.new()
  text(0.5, 0.5, g, cex = 1.7, font = 2, srt = 90)

  samples <- samples_by_geno[[g]]
  for (i in seq_len(n_cols)) {
    if (i <= length(samples)) {
      draw_sample_circos(samples[i])
    } else {
      plot.new()
    }
  }
}

mtext(
  paste0(
    "Novel retroviral insertion sites (passed rules 1-",
    if (opts$apply_rule6) "6)" else "5)"
  ),
  side = 3,
  outer = TRUE,
  cex = 1.3,
  font = 2,
  line = 0.5
)
# legend along the bottom margin
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
plot.new()
legend_items <- data.frame(
  label = c("+ strand site", "- strand site"),
  pch = c(19, 19),
  lty = c(NA, NA),
  col = strand_col[c("+", "-")]
)
if (has_sources) {
  legend_items <- rbind(
    legend_items,
    data.frame(
      label = c(
        "source element",
        "link: only source candidate",
        "link: one of several candidates"
      ),
      pch = c(17, NA, NA),
      lty = c(NA, 1, 2),
      col = c(source_col, "grey40", "grey40")
    )
  )
}
legend(
  "bottom",
  legend = legend_items$label,
  pch = legend_items$pch,
  lty = legend_items$lty,
  col = legend_items$col,
  lwd = 1.5,
  ncol = 3,
  bty = "n",
  cex = 1.2,
  pt.cex = 1.3,
  inset = 0.005,
  seg.len = 2.5
)

invisible(dev.off())
message(sprintf("Wrote %s", opts$output))
