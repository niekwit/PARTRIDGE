#!/usr/bin/env Rscript

# One circos plot per sample of the somatic insertion sites that
# flag_novel_insertions.py flagged as possible novel insertions (all five
# manual validation rules evaluated and passed), with one row of plots per
# genotype. Sites are drawn on the primary chromosomes (autosomes and X) and
# coloured by strand. With --include-strain-segment FALSE, sites marked
# "on_strain_segment" (annotation 6: in a cluster on a non-reference strain
# segment of their sample, probably inherited) are left out.
#
# Input:
#   --flagged-xlsx  flag_novel_insertions.py output (sheet "insertions"). Its
#                   "mouse" column holds the Expt.ID of the sample with the
#                   site, or "multi" for sites in several samples (skipped).
#   --metadata      metadata xlsx with Expt.ID, mouse and genotype columns.
#                   Every sample in it gets a plot, also those without sites.
#   --fai           FASTA index of the genome (chromosome sizes)
#
# Based on circos_novel_insertions.R (Nazareno).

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
  "  --include-strain-segment TRUE|FALSE",
  "                          Draw sites marked on_strain_segment (default:",
  "                          TRUE)",
  sep = "\n"
)

parse_args <- function(argv) {
  opts <- list(
    genotype_column = "genotype",
    reference_genotype = "WT",
    include_strain_segment = "TRUE"
  )
  keys <- c(
    "--flagged-xlsx",
    "--metadata",
    "--fai",
    "--output",
    "--genotype-column",
    "--reference-genotype",
    "--include-strain-segment"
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
  opts$include_strain_segment <- as.logical(opts$include_strain_segment)
  if (is.na(opts$include_strain_segment)) {
    stop("--include-strain-segment must be TRUE or FALSE", call. = FALSE)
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
chrom_sizes <- fai[grepl("^([0-9]+|X)$", bare), ]
bare <- sub("^chr", "", chrom_sizes$seqname)
chrom_sizes <- chrom_sizes[
  order(bare == "X", suppressWarnings(as.integer(bare))),
]
if (nrow(chrom_sizes) == 0) {
  stop(sprintf("No primary chromosomes found in %s", opts$fai), call. = FALSE)
}
chrom_levels <- chrom_sizes$seqname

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

# Somatic sites that passed every rule; a site with a rule left unevaluated
# (e.g. rule 2 without a repeat annotation) has not passed all five
passed <- subset(
  flagged,
  mouse != "multi" &
    as.logical(possible_novel_insertion) %in% TRUE &
    (is.na(rules_not_evaluated) | rules_not_evaluated == "")
)
if (!opts$include_strain_segment) {
  if (!"on_strain_segment" %in% names(passed)) {
    stop(
      sprintf(
        "--include-strain-segment FALSE needs column on_strain_segment in %s",
        opts$flagged_xlsx
      ),
      call. = FALSE
    )
  }
  on_segment <- as.logical(passed$on_strain_segment) %in% TRUE
  message(sprintf(
    "%d passing site(s) on a strain segment are not drawn",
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

  # insertion sites, coloured by strand
  circos.track(
    sectors = chr_factor,
    ylim = c(0, 1),
    track.height = 0.18,
    panel.fun = function(x, y) {
      sub <- d[d$seqname == CELL_META$sector.index, ]
      if (nrow(sub) > 0) {
        circos.points(
          sub$first_bp,
          rep(0.5, nrow(sub)),
          pch = 19,
          cex = 1,
          col = strand_col[sub$strand]
        )
      }
    },
    bg.border = NA
  )
  circos.clear()

  title(
    paste0(edf$label[edf$Expt.ID == sample_id], "\nn = ", nrow(d)),
    cex.main = 1.1,
    line = 1
  )
}

dir.create(dirname(opts$output), showWarnings = FALSE, recursive = TRUE)
pdf(opts$output, width = 3 * (n_cols + 0.45), height = 3.8 * n_rows + 1)
par(oma = c(3, 1, 3, 1))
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
    "Novel retroviral insertion sites (passed rules 1-5",
    if (opts$include_strain_segment) ")" else ", not on a strain segment)"
  ),
  side = 3,
  outer = TRUE,
  cex = 1.3,
  font = 2,
  line = 0.5
)
mtext(
  "+ strand",
  side = 1,
  outer = TRUE,
  line = 1,
  at = 0.4,
  cex = 0.9,
  col = strand_col["+"],
  font = 2
)
mtext(
  "- strand",
  side = 1,
  outer = TRUE,
  line = 1,
  at = 0.6,
  cex = 0.9,
  col = strand_col["-"],
  font = 2
)

invisible(dev.off())
message(sprintf("Wrote %s", opts$output))
