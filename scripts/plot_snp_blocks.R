#!/usr/bin/env Rscript

# Genome-wide non-reference SNP fractions per sample (output of
# partridge/strain_segments.py), with each sample's single-mouse insertion
# sites as red ticks. One row per sample, one column per chromosome; bars are
# the fraction of informative SNPs that are heterozygous (one copy) or
# homozygous non-reference in that sample and bin. A sample whose bars are
# raised over several adjacent bins, compared with the other samples in the
# same bins, carries a segment from another strain background there; single-
# mouse insertion sites inside it are probably inherited, not somatic.

suppressMessages({
  library(tidyverse)
})

usage <- paste(
  "Usage: Rscript plot_snp_blocks.R --bins FILE --sites FILE --output FILE",
  "",
  "  --bins FILE    snp_bins.tsv from strain_segments.py",
  "  --sites FILE   single_mouse_sites.tsv from strain_segments.py",
  "  --output FILE  output PDF",
  "  --min-snps N   bins with fewer genotyped SNPs are not drawn (default 20)",
  sep = "\n"
)

parse_args <- function(argv) {
  opts <- list(min_snps = "20")
  keys <- c("--bins", "--sites", "--output", "--min-snps")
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
  missing <- setdiff(c("bins", "sites", "output"), names(opts))
  if (length(missing) > 0) {
    stop(
      sprintf(
        "Missing required argument(s): %s\n\n%s",
        paste0("--", missing, collapse = ", "),
        usage
      ),
      call. = FALSE
    )
  }
  opts$min_snps <- as.integer(opts$min_snps)
  opts
}

opts <- parse_args(commandArgs(trailingOnly = TRUE))

# explicit types: an empty table (no informative SNPs, e.g. a single sample)
# would otherwise be read as text columns
bins <- read_tsv(
  opts$bins,
  col_types = cols(
    sample = "c",
    chrom = "c",
    bin = "d",
    called = "d",
    het = "d",
    hom = "d",
    frac_het = "d",
    frac_hom = "d",
    start = "d",
    end = "d"
  )
)
sites <- read_tsv(
  opts$sites,
  col_types = cols(sample = "c", chrom = "c", first_bp = "d", n = "d")
)

if (sum(bins$called >= opts$min_snps) == 0) {
  message(sprintf(
    "No bin with at least %d informative SNPs; writing an empty plot",
    opts$min_snps
  ))
  p <- ggplot() +
    annotate(
      "text",
      x = 0,
      y = 0,
      label = sprintf(
        "No bin with at least %d informative SNPs",
        opts$min_snps
      )
    ) +
    theme_void()
  ggsave(opts$output, p, width = 7, height = 3)
  quit(save = "no", status = 0)
}

# chromosome order: numeric chromosomes first, then the others (X, Y)
chroms <- unique(bins$chrom)
num <- suppressWarnings(as.integer(chroms))
chrom_levels <- c(
  as.character(sort(num[!is.na(num)])),
  sort(chroms[is.na(num)])
)

bins <- bins |>
  filter(called >= opts$min_snps) |>
  mutate(chrom = factor(chrom, levels = chrom_levels)) |>
  pivot_longer(
    c(frac_het, frac_hom),
    names_to = "genotype",
    values_to = "fraction"
  ) |>
  mutate(
    genotype = recode(
      genotype,
      frac_het = "heterozygous",
      frac_hom = "homozygous non-reference"
    ),
    mid_mb = (start + end) / 2e6,
    width_mb = (end - start) / 1e6
  )

sites <- sites |>
  filter(chrom %in% chrom_levels, sample %in% bins$sample) |>
  mutate(chrom = factor(chrom, levels = chrom_levels))

p <- ggplot(bins, aes(x = mid_mb, y = fraction, fill = genotype)) +
  geom_col(aes(width = width_mb), position = "stack") +
  geom_rug(
    data = sites,
    aes(x = first_bp / 1e6),
    inherit.aes = FALSE,
    sides = "t",
    colour = "#d7301f",
    length = unit(0.25, "npc")
  ) +
  facet_grid(sample ~ chrom, scales = "free_x", space = "free_x") +
  scale_fill_manual(
    values = c(
      heterozygous = "#4c72b0",
      `homozygous non-reference` = "#222222"
    )
  ) +
  scale_y_continuous(breaks = c(0, 0.5, 1)) +
  labs(
    x = sprintf(
      "Chromosome position (%g Mb bins)",
      unique(bins$width_mb)[1]
    ),
    y = "Fraction of informative SNPs",
    fill = NULL,
    title = "Non-reference SNPs per sample; red ticks: single-mouse insertion sites"
  ) +
  theme_bw(base_size = 8) +
  theme(
    panel.grid = element_blank(),
    panel.spacing = unit(0.5, "mm"),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    strip.text.y = element_text(angle = 0),
    legend.position = "bottom"
  )

n_samples <- length(unique(bins$sample))
ggsave(
  opts$output,
  p,
  width = 14,
  height = max(4, 1.5 + 0.65 * n_samples),
  limitsize = FALSE
)
