#!/usr/bin/env Rscript

# Inherited (germline) insertion sites over the chromosomes: one panel per
# chromosome, one segment per site whose height is the number of samples
# with the site. Inherited sites are those found in more than one sample
# ("mouse" == "multi" in the audit/flagged table); flag_novel_insertions.py
# does not evaluate them, so all of them are drawn. Sites are strand
# agnostic: a site found on both strands is drawn once.
#
# Input:
#   --flagged-xlsx  flag_novel_insertions.py output (sheet "insertions"); needs
#                   the "n_mice" column written by collect_insertions.R
#   --fai           FASTA index of the genome (chromosome sizes)
#
# Based on plot_insertions_chromosomes.R by a lab member.

suppressMessages({
  library(tidyverse)
  library(cowplot)
  library(openxlsx)
})

usage <- paste(
  "Usage: Rscript plot_inherited_insertions.R [options]",
  "",
  "Required:",
  "  --flagged-xlsx FILE  flag_novel_insertions.py output",
  "  --fai FILE           FASTA index (.fai) of the genome",
  "  --output FILE        Output PDF",
  sep = "\n"
)

parse_args <- function(argv) {
  opts <- list()
  keys <- c("--flagged-xlsx", "--fai", "--output")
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
  missing <- setdiff(c("flagged_xlsx", "fai", "output"), names(opts))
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
  opts
}

opts <- parse_args(commandArgs(trailingOnly = TRUE))

## Chromosomes -------------------------------------------------------------
# Primary autosomes, X and Y, named with or without "chr" as in the genome
chrom_sizes <- read_tsv(
  opts$fai,
  col_names = c("seqname", "length"),
  col_types = "cd---"
) |>
  mutate(bare = sub("^chr", "", seqname)) |>
  filter(grepl("^([0-9]+|X|Y)$", bare)) |>
  arrange(bare %in% c("X", "Y"), suppressWarnings(as.integer(bare)), bare)
if (nrow(chrom_sizes) == 0) {
  stop(sprintf("No primary chromosomes found in %s", opts$fai), call. = FALSE)
}
chrom_levels <- chrom_sizes$seqname

## Insertion sites ---------------------------------------------------------
flagged <- read.xlsx(opts$flagged_xlsx, sheet = "insertions")
missing <- setdiff(c("seqname", "first_bp", "mouse", "n_mice"), names(flagged))
if (length(missing) > 0) {
  stop(
    sprintf(
      "Column(s) missing from %s: %s%s",
      opts$flagged_xlsx,
      paste(missing, collapse = ", "),
      if ("n_mice" %in% missing) {
        " (n_mice is written by collect_insertions.R; rerun it)"
      } else {
        ""
      }
    ),
    call. = FALSE
  )
}

inherited <- flagged |>
  mutate(
    seqname = as.character(seqname),
    mouse = trimws(as.character(mouse))
  ) |>
  filter(mouse == "multi")
off_chrom <- sum(!inherited$seqname %in% chrom_levels)
if (off_chrom > 0) {
  message(sprintf(
    "%d inherited site(s) not on %s are not drawn",
    off_chrom,
    paste(chrom_levels, collapse = ",")
  ))
}
inherited <- inherited |>
  filter(seqname %in% chrom_levels) |>
  distinct(seqname, first_bp, n_mice) |>
  mutate(seqname = factor(seqname, levels = chrom_levels))
message(sprintf("%d inherited site(s) drawn", nrow(inherited)))

## Plot --------------------------------------------------------------------
title <- "Inherited retroviral insertion sites over chromosomes"
dir.create(dirname(opts$output), showWarnings = FALSE, recursive = TRUE)

if (nrow(inherited) == 0) {
  p <- ggdraw() +
    draw_label(paste0(title, "\n\nNo inherited sites found"), size = 12)
  ggsave(opts$output, p, width = 10, height = 4)
  message(sprintf("No inherited sites; wrote placeholder %s", opts$output))
  quit(status = 0)
}

p <- ggplot(
  inherited,
  aes(x = first_bp, xend = first_bp, y = 0, yend = n_mice)
) +
  geom_segment(colour = "#2c7fb8", linewidth = 0.4) +
  geom_hline(yintercept = 1, colour = "red", linetype = "dotted") +
  facet_grid(seqname ~ ., drop = TRUE) +
  scale_x_continuous(
    limits = c(0, max(chrom_sizes$length)),
    expand = c(0, 0),
    labels = scales::label_number(scale = 1e-6, suffix = " Mb")
  ) +
  scale_y_continuous(breaks = scales::breaks_pretty(n = 2)) +
  labs(
    title = title,
    x = "Position (Mb)",
    y = "Number of samples with the site"
  ) +
  theme_cowplot(font_size = 10) +
  theme(
    strip.text.y = element_text(angle = 0),
    panel.spacing = unit(1, "lines")
  )

n_panels <- length(unique(inherited$seqname))
ggsave(opts$output, p, width = 10, height = max(3, 0.6 * n_panels + 1.5))
message(sprintf("Wrote %s", opts$output))
