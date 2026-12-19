#!/usr/bin/env Rscript

# Variant allele frequency (VAF) of insertion sites by group, as a check on
# which single-mouse sites are somatic: one point per site and sample, with
# its exact confidence interval, on a log scale, and the median per group.
#   - Somatic candidates: single-mouse sites not on a strain segment
#   - On strain segment: single-mouse sites with on_strain_segment TRUE,
#     probably inherited polymorphisms of a non-reference strain background
#   - Inherited: sites found in several samples ("multi"), in the samples
#     that carry them (calculate_vaf.R "carrier"; n > 0 in older tables);
#     the germline control
#   - Inherited, one carrier: "multi" sites with a single carrier once
#     index-hopped reads are discounted (calculate_vaf.R "single_carrier"),
#     i.e. private insertions to review; shown only when there are any
# Germline insertions are expected near 0.5 (heterozygous) or 1
# (homozygous), drawn as dashed lines; somatic insertions well below.
# Colour: genotype of the sample (calculate_vaf.R "genotype"; one colour
# without it). Shape: circles have a source identical to the insertion
# (calculate_vaf.R "source_identical"); triangles do not, and their VAF can be
# too low because the insertion is captured less efficiently than its source.
#
# Input:
#   --vaf-xlsx  calculate_vaf.R output; needs name, Expt.ID, n, vaf,
#               vaf_ci_lower, vaf_ci_upper and n_mice (collect_insertions.R).
#               on_strain_segment (flag_novel_insertions.py) is taken from
#               this table, or else from --flagged-xlsx.
#   --flagged-xlsx  optional flag_novel_insertions.py output; gives
#               on_strain_segment (by site name and sample) when the VAF table
#               lacks it, e.g. after a rerun on a manually validated audit
#               table. Without either, no site counts as on a strain segment.
#
# Rows without a VAF (no source coverage), inherited sites in samples
# without the site (n = 0, VAF 0, which a log scale cannot show) and in
# samples with only index-hopped reads (not carriers) are left out; their
# numbers are given in the caption.

suppressMessages({
  library(tidyverse)
  library(cowplot)
  library(openxlsx)
})

usage <- paste(
  "Usage: Rscript plot_vaf.R [options]",
  "",
  "Required:",
  "  --vaf-xlsx FILE  calculate_vaf.R output",
  "  --output FILE    Output PDF",
  "",
  "Optional:",
  "  --flagged-xlsx FILE  flag_novel_insertions.py output, for",
  "                       on_strain_segment",
  sep = "\n"
)

parse_args <- function(argv) {
  opts <- list()
  keys <- c("--vaf-xlsx", "--output", "--flagged-xlsx")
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
  missing <- setdiff(c("vaf_xlsx", "output"), names(opts))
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

# Chart ink: text and reference lines in neutral greys
# categorical slots in fixed order (blue, orange, aqua, ...); in a scatter
# only the first three are separable for colour-blind readers, so more
# genotypes are warned about. Unknown genotypes are grey.
GENOTYPE_COLOURS <- c(
  "#257de0",
  "#f47230",
  "#00b894",
  "#f2a600",
  "#ee7fac",
  "#008a17",
  "#6a4ce2",
  "#ec4647"
)
UNKNOWN_COLOUR <- "#9c9c9c"
TEXT_PRIMARY <- "#191919"
TEXT_SECONDARY <- "#666666"
GROUPS <- c(
  "Somatic candidates",
  "On strain segment",
  "Inherited",
  "Inherited, one carrier"
)
SOURCE_LEVELS <- c("Identical", "Not identical", "Unknown")
SOURCE_SHAPES <- c(Identical = 21, `Not identical` = 24, Unknown = 23)

## Read and group ------------------------------------------------------------

vaf <- read.xlsx(opts$vaf_xlsx)
required <- c(
  "name",
  "Expt.ID",
  "n",
  "vaf",
  "vaf_ci_lower",
  "vaf_ci_upper",
  "n_mice"
)
missing <- setdiff(required, names(vaf))
if (length(missing) > 0) {
  stop(
    sprintf(
      "Column(s) missing from %s: %s",
      opts$vaf_xlsx,
      paste(missing, collapse = ", ")
    ),
    call. = FALSE
  )
}
if (!"on_strain_segment" %in% names(vaf)) {
  if (!is.null(opts$flagged_xlsx)) {
    flagged <- read.xlsx(opts$flagged_xlsx, sheet = "insertions")
    # opposite-strand sites at one position share a name
    key <- if ("strand" %in% intersect(names(vaf), names(flagged))) {
      c("name", "strand", "Expt.ID")
    } else {
      c("name", "Expt.ID")
    }
    flagged <- flagged |>
      mutate(
        Expt.ID = trimws(as.character(mouse)),
        on_strain_segment = as.logical(on_strain_segment)
      ) |>
      select(all_of(c(key, "on_strain_segment"))) |>
      distinct(across(all_of(key)), .keep_all = TRUE)
    vaf <- vaf |>
      mutate(Expt.ID = as.character(Expt.ID)) |>
      left_join(flagged, by = key)
    message("on_strain_segment taken from ", opts$flagged_xlsx)
  } else {
    vaf$on_strain_segment <- rep(FALSE, nrow(vaf))
  }
}

# Carrier and source-match columns of calculate_vaf.R; older tables lack them
if (!"carrier" %in% names(vaf)) {
  vaf$carrier <- as.numeric(vaf$n) > 0
}
if (!"single_carrier" %in% names(vaf)) {
  vaf$single_carrier <- rep(FALSE, nrow(vaf))
}
if (!"source_identical" %in% names(vaf)) {
  vaf$source_identical <- rep(NA, nrow(vaf))
}

vaf <- vaf |>
  mutate(
    n_mice = as.numeric(n_mice),
    on_strain_segment = as.logical(on_strain_segment) %in% TRUE,
    carrier = as.logical(carrier) %in% TRUE,
    group = case_when(
      n_mice > 1 & as.logical(single_carrier) %in% TRUE ~
        "Inherited, one carrier",
      n_mice > 1 ~ "Inherited",
      on_strain_segment ~ "On strain segment",
      TRUE ~ "Somatic candidates"
    ),
    source_match = factor(
      case_when(
        as.logical(source_identical) %in% TRUE ~ "Identical",
        as.logical(source_identical) %in% FALSE ~ "Not identical",
        TRUE ~ "Unknown"
      ),
      levels = SOURCE_LEVELS
    )
  )

# Genotype order: WT first, then alphabetical; colours follow the genotype,
# not its rank, so they stay the same when a group lacks a genotype
if (!"genotype" %in% names(vaf)) {
  vaf$genotype <- rep(NA_character_, nrow(vaf))
}
vaf$genotype <- trimws(as.character(vaf$genotype))
vaf$genotype[vaf$genotype %in% c("", "NA")] <- NA
genotypes <- sort(unique(na.omit(vaf$genotype)))
genotypes <- c(intersect("WT", genotypes), setdiff(genotypes, "WT"))
if (length(genotypes) > length(GENOTYPE_COLOURS)) {
  stop(
    sprintf(
      "%d genotypes; at most %d can be coloured",
      length(genotypes),
      length(GENOTYPE_COLOURS)
    ),
    call. = FALSE
  )
}
if (length(genotypes) > 3) {
  warning(
    "more than 3 genotypes: their colours are hard to tell apart with ",
    "colour blindness",
    call. = FALSE
  )
}
genotype_colours <- setNames(
  GENOTYPE_COLOURS[seq_along(genotypes)],
  genotypes
)
if (anyNA(vaf$genotype)) {
  vaf$genotype[is.na(vaf$genotype)] <- "Unknown"
  # replaces a genotype named "Unknown", so the factor levels stay unique
  genotype_colours["Unknown"] <- UNKNOWN_COLOUR
}
vaf$genotype <- factor(vaf$genotype, levels = names(genotype_colours))

no_vaf <- sum(is.na(vaf$vaf))
inherited <- !is.na(vaf$vaf) & vaf$n_mice > 1
non_carrier <- sum(inherited & vaf$n == 0)
# carrier is FALSE here also for samples that cannot be judged (no VAF),
# which inherited already leaves out
hopped <- sum(inherited & vaf$n > 0 & !vaf$carrier)
# the one-carrier group is drawn only when there is such a site
groups <- if (any(vaf$group == "Inherited, one carrier")) {
  GROUPS
} else {
  head(GROUPS, -1)
}
plotted <- vaf |>
  filter(!is.na(vaf), vaf > 0, carrier) |>
  mutate(
    # with n > 0 the lower bound is positive; a bound of 0 (or missing)
    # cannot be drawn on a log scale, so only such bounds are moved to below
    # the smallest positive value
    vaf_ci_lower = ifelse(
      !is.na(vaf_ci_lower) & vaf_ci_lower > 0,
      vaf_ci_lower,
      min(c(vaf_ci_lower[vaf_ci_lower > 0], vaf), na.rm = TRUE) / 10
    )
  )

counts <- plotted |>
  group_by(group) |>
  summarise(
    sites = n_distinct(name),
    points = n(),
    median = median(vaf),
    .groups = "drop"
  ) |>
  right_join(tibble(group = groups), by = "group") |>
  mutate(
    sites = coalesce(sites, 0L),
    points = coalesce(points, 0L),
    label = sprintf(
      "%s\n%d site%s, %d sample row%s",
      group,
      sites,
      ifelse(sites == 1, "", "s"),
      points,
      ifelse(points == 1, "", "s")
    )
  )
plotted <- plotted |>
  mutate(group = factor(group, levels = groups))
counts <- counts |>
  mutate(group = factor(group, levels = groups))
message(paste(
  sprintf(
    "%s: %d site(s), %d point(s), median VAF %s",
    counts$group,
    counts$sites,
    counts$points,
    signif(counts$median, 3)
  ),
  collapse = "\n"
))

# c() drops the NULL of a missing line, so no blank line is left
caption <- paste(
  c(
    paste(
      "One point per site and sample, with its exact confidence interval",
      "(calculate_vaf.R). Bars: median per group."
    ),
    "Dashed lines: germline heterozygous (0.5) and homozygous (1).",
    if (any(vaf$source_match == "Not identical")) {
      paste(
        "Triangles: source not identical to the insertion; the VAF can be",
        "too low because the insertion is captured less efficiently."
      )
    },
    sprintf(
      "Not shown: %d row(s) without a source coverage, %d inherited site/sample pair(s) without the site (VAF 0),",
      no_vaf,
      non_carrier
    ),
    sprintf(
      "%d with only index-hopped reads (VAF below the carrier fraction of the site's highest VAF).",
      hopped
    )
  ),
  collapse = "\n"
)

## Plot ----------------------------------------------------------------------

theme_vaf <- theme_cowplot(font_size = 11) +
  theme(
    axis.text = element_text(colour = TEXT_SECONDARY),
    axis.title = element_text(colour = TEXT_PRIMARY),
    axis.line = element_line(colour = TEXT_SECONDARY, linewidth = 0.3),
    axis.ticks = element_line(colour = TEXT_SECONDARY, linewidth = 0.3),
    panel.grid.major.y = element_line(colour = "#e6e6e6", linewidth = 0.3),
    plot.caption = element_text(
      colour = TEXT_SECONDARY,
      hjust = 0,
      size = 8,
      lineheight = 1.1
    ),
    plot.caption.position = "plot",
    plot.title = element_text(colour = TEXT_PRIMARY, face = "bold"),
    plot.title.position = "plot",
    legend.position = "top",
    legend.justification = "left",
    legend.title = element_text(colour = TEXT_PRIMARY, size = 10),
    legend.text = element_text(colour = TEXT_SECONDARY, size = 9)
  )

if (nrow(plotted) == 0) {
  p <- ggplot() +
    annotate(
      "text",
      x = 0,
      y = 0,
      label = "No site with a VAF above 0",
      colour = TEXT_SECONDARY
    ) +
    labs(caption = caption) +
    theme_void() +
    theme(
      plot.caption = element_text(
        colour = TEXT_SECONDARY,
        hjust = 0,
        size = 8,
        lineheight = 1.1
      )
    )
} else {
  jitter <- position_jitter(width = 0.15, height = 0, seed = 1)
  p <- ggplot(plotted, aes(x = group, y = vaf)) +
    geom_hline(
      yintercept = c(0.5, 1),
      linetype = "dashed",
      colour = TEXT_SECONDARY,
      linewidth = 0.4
    ) +
    geom_linerange(
      aes(ymin = vaf_ci_lower, ymax = vaf_ci_upper, colour = genotype),
      position = jitter,
      alpha = 0.3,
      linewidth = 0.4,
      show.legend = FALSE
    ) +
    # fill: genotype; shape: source match; the white outline is a surface
    # ring that keeps overlapping points apart
    geom_point(
      aes(shape = source_match, fill = genotype),
      position = jitter,
      size = 2.3,
      colour = "white",
      stroke = 0.4,
      alpha = 0.9
    ) +
    scale_colour_manual(values = genotype_colours, drop = FALSE) +
    scale_fill_manual(
      name = "Genotype",
      values = genotype_colours,
      drop = FALSE
    ) +
    scale_shape_manual(name = "Source", values = SOURCE_SHAPES, drop = TRUE) +
    guides(
      fill = guide_legend(
        order = 1,
        override.aes = list(shape = 21, size = 3)
      ),
      shape = guide_legend(
        order = 2,
        override.aes = list(fill = TEXT_SECONDARY, size = 3)
      )
    ) +
    geom_errorbar(
      data = counts |> filter(points > 0),
      aes(x = group, ymin = median, ymax = median),
      inherit.aes = FALSE,
      width = 0.45,
      linewidth = 0.8,
      colour = TEXT_PRIMARY
    ) +
    annotate(
      "text",
      x = length(groups) + 0.5,
      y = c(0.5, 1),
      label = c("0.5", "1"),
      hjust = 1,
      vjust = -0.4,
      size = 3,
      colour = TEXT_SECONDARY
    ) +
    scale_x_discrete(
      drop = FALSE,
      labels = setNames(counts$label, as.character(counts$group))
    ) +
    scale_y_log10(
      labels = function(x) format(x, scientific = FALSE, drop0trailing = TRUE)
    ) +
    labs(
      title = "Variant allele frequency of insertion sites",
      x = NULL,
      y = "VAF (insertion / source molecules)",
      caption = caption
    ) +
    theme_vaf
}

# wider with the fourth group, so the group labels do not touch
ggsave(opts$output, p, width = 2 + 1.75 * length(groups), height = 5.5)
message(sprintf("Wrote %s", opts$output))
