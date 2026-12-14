#!/usr/bin/env Rscript

# Variant allele frequency (VAF) of insertion sites by group, as a check on
# which single-mouse sites are somatic: one point per site and sample, with
# its exact confidence interval, on a log scale, and the median per group.
#   - Somatic candidates: single-mouse sites not on a strain segment
#   - On strain segment: single-mouse sites with on_strain_segment TRUE,
#     probably inherited polymorphisms of a non-reference strain background
#   - Inherited: sites found in several samples ("multi"), in the samples
#     that carry them (n > 0); the germline control
# Germline insertions are expected near 0.5 (heterozygous) or 1
# (homozygous), drawn as dashed lines; somatic insertions well below.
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
# Rows without a VAF (no source coverage) and inherited sites in samples
# without the site (n = 0, VAF 0, which a log scale cannot show) are left
# out; their numbers are given in the caption.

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

# Chart ink: one series colour; text and reference lines in neutral greys
POINT_COLOUR <- "#257de0"
TEXT_PRIMARY <- "#191919"
TEXT_SECONDARY <- "#666666"
GROUPS <- c("Somatic candidates", "On strain segment", "Inherited")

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
    flagged <- read.xlsx(opts$flagged_xlsx, sheet = "insertions") |>
      transmute(
        name,
        Expt.ID = trimws(as.character(mouse)),
        on_strain_segment = as.logical(on_strain_segment)
      ) |>
      distinct(name, Expt.ID, .keep_all = TRUE)
    vaf <- vaf |>
      mutate(Expt.ID = as.character(Expt.ID)) |>
      left_join(flagged, by = c("name", "Expt.ID"))
    message("on_strain_segment taken from ", opts$flagged_xlsx)
  } else {
    vaf$on_strain_segment <- FALSE
  }
}

vaf <- vaf |>
  mutate(
    n_mice = as.numeric(n_mice),
    on_strain_segment = as.logical(on_strain_segment) %in% TRUE,
    group = case_when(
      n_mice > 1 ~ "Inherited",
      on_strain_segment ~ "On strain segment",
      TRUE ~ "Somatic candidates"
    )
  )

no_vaf <- sum(is.na(vaf$vaf))
non_carrier <- sum(!is.na(vaf$vaf) & vaf$group == "Inherited" & vaf$n == 0)
plotted <- vaf |>
  filter(!is.na(vaf), vaf > 0) |>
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
  right_join(tibble(group = GROUPS), by = "group") |>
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
  mutate(group = factor(group, levels = GROUPS))
counts <- counts |>
  mutate(group = factor(group, levels = GROUPS))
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

caption <- paste(
  paste(
    "One point per site and sample, with its exact confidence interval",
    "(calculate_vaf.R). Bars: median per group."
  ),
  "Dashed lines: germline heterozygous (0.5) and homozygous (1).",
  sprintf(
    "Not shown: %d row(s) without a source coverage, %d inherited site/sample pair(s) without the site (VAF 0).",
    no_vaf,
    non_carrier
  ),
  sep = "\n"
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
    plot.title.position = "plot"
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
      aes(ymin = vaf_ci_lower, ymax = vaf_ci_upper),
      position = jitter,
      colour = POINT_COLOUR,
      alpha = 0.3,
      linewidth = 0.4
    ) +
    # white stroke: a surface ring that keeps overlapping points apart
    geom_point(
      position = jitter,
      shape = 21,
      size = 2.2,
      fill = POINT_COLOUR,
      colour = "white",
      stroke = 0.4,
      alpha = 0.85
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
      x = length(GROUPS) + 0.5,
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

ggsave(opts$output, p, width = 7, height = 5.5)
message(sprintf("Wrote %s", opts$output))
