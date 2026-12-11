library(ggplot2)
library(patchwork)
library(jsonlite)

stopifnot(
  requireNamespace("svglite", quietly = TRUE)
)

# ==================================================
# Configuration
# ==================================================

STATS <- paste0(
  "artifacts/homology_split/v1/",
  "descriptive_statistics"
)

OUTPUT <- "figures/dataset"

dir.create(
  OUTPUT,
  recursive = TRUE,
  showWarnings = FALSE
)

SUMMARY <- fromJSON(
  file.path(STATS, "summary.json")
)

stopifnot(
  SUMMARY$status == "PASS"
)

# ==================================================
# Publication colour palette
# ==================================================

BLUE   <- "#4477AA"
TEAL   <- "#228833"
GOLD   <- "#CCBB44"
PURPLE <- "#AA3377"
GREY   <- "#999999"
DARK   <- "#333333"

SIZE_LEVELS <- c(
  "S", "M", "L", "XL", "XXL", ">XXL"
)

CLASS_LEVELS <- c(
  "Unmodified backbone",
  "Terminally modified backbone",
  "Disulfide-containing"
)

CLASS_COLORS <- c(

  "Unmodified backbone" =
    BLUE,

  "Terminally modified backbone" =
    TEAL,

  "Disulfide-containing" =
    GOLD
)

# ==================================================
# Publication theme
# ==================================================

theme_publication <- function() {

  theme_classic(
    base_size = 10,
    base_family = "sans"
  ) +

    theme(

      plot.title = element_text(
        face = "bold",
        size = 10,
        margin = margin(b = 7)
      ),

      plot.subtitle = element_text(
        size = 8,
        colour = DARK,
        margin = margin(b = 6)
      ),

      plot.tag = element_text(
        face = "bold",
        size = 14
      ),

      axis.title = element_text(
        size = 9
      ),

      axis.text = element_text(
        size = 8,
        colour = DARK
      ),

      axis.line = element_line(
        linewidth = 0.35
      ),

      axis.ticks = element_line(
        linewidth = 0.35
      ),

      panel.grid.major.y = element_line(
        colour = "#E6E6E6",
        linewidth = 0.25
      ),

      legend.position = "none",

      plot.margin = margin(
        7, 12, 7, 7
      )
    )
}

theme_set(
  theme_publication()
)

# ==================================================
# Helper functions
# ==================================================

sha256 <- function(path) {

  result <- system2(
    "sha256sum",
    shQuote(path),
    stdout = TRUE
  )

  hash <- strsplit(
    result[1], "\\s+"
  )[[1]][1]

  stopifnot(
    grepl("^[a-f0-9]{64}$", hash)
  )

  hash
}

load_table <- function(filename) {

  path <- file.path(
    STATS, filename
  )

  stopifnot(
    file.exists(path),

    sha256(path) ==
      SUMMARY$output_sha256[[filename]]
  )

  read.csv(
    path,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

comma <- function(x) {

  format(
    x,
    big.mark = ",",
    scientific = FALSE,
    trim = TRUE
  )
}

count_percentage <- function(count, percentage) {

  paste0(
    comma(count),
    "\n(",
    sprintf("%.1f", percentage),
    "%)"
  )
}

save_figure <- function(
    plot,
    filename,
    width,
    height
) {

  pdf_device <- if (
    capabilities("cairo")
  ) {

    grDevices::cairo_pdf

  } else {

    grDevices::pdf

  }

  ggsave(

    filename = file.path(
      OUTPUT,
      paste0(filename, ".pdf")
    ),

    plot = plot,

    width = width,

    height = height,

    units = "in",

    device = pdf_device,

    bg = "white"
  )

  ggsave(

    filename = file.path(
      OUTPUT,
      paste0(filename, ".svg")
    ),

    plot = plot,

    width = width,

    height = height,

    units = "in",

    device = svglite::svglite,

    bg = "white"
  )

  ggsave(

    filename = file.path(
      OUTPUT,
      paste0(filename, ".png")
    ),

    plot = plot,

    width = width,

    height = height,

    units = "in",

    dpi = 600,

    bg = "white"
  )

  cat(
    "SAVED:",
    filename,
    "(PDF, SVG, PNG)\n"
  )
}

# ==================================================
# Generic horizontal bar plot
# ==================================================

horizontal_counts <- function(
    df,
    category_column,
    count_column,
    x_label,
    title,
    color = BLUE
) {

  df$category <- factor(

    df[[category_column]],

    levels = rev(
      unique(df[[category_column]])
    )
  )

  df$value <- df[[count_column]]

  ggplot(

    df,

    aes(
      x = value,
      y = category
    )

  ) +

    geom_col(
      fill = color,
      width = 0.65
    ) +

    geom_text(

      aes(
        label = comma(value)
      ),

      hjust = -0.15,

      size = 2.8
    ) +

    scale_x_continuous(

      labels = comma,

      expand = expansion(
        mult = c(0, 0.24)
      )
    ) +

    labs(

      title = title,

      x = x_label,

      y = NULL
    ) +

    theme(

      panel.grid.major.y =
        element_blank(),

      panel.grid.major.x =
        element_line(
          colour = "#E6E6E6",
          linewidth = 0.25
        )
    )
}

# ==================================================
# MAIN FIGURE
# Panel A: Dataset curation
# ==================================================

flow <- load_table(
  "dataset_flow.csv"
)

flow$stage <- factor(

  flow$stage,

  levels = rev(flow$stage)
)

p_flow <- ggplot(

  flow,

  aes(
    x = peptide_count,
    y = stage,
    fill = stage
  )

) +

  geom_col(
    width = 0.65
  ) +

  geom_text(

    aes(
      label = comma(peptide_count)
    ),

    hjust = -0.15,

    size = 2.8
  ) +

  scale_fill_manual(

    values = c(

      "Canonical peptide dataset" = GREY,

      "AF3 QC-pass cohort" = BLUE,

      "GFN2-xTB/DFT\nQC-approved benchmark" = TEAL
    )
  ) +

  scale_x_continuous(

    labels = comma,

    expand = expansion(
      mult = c(0, 0.25)
    )
  ) +

  labs(

    title = "Dataset curation",

    x = "Number of peptides",

    y = NULL
  ) +

  theme(

    panel.grid.major.y =
      element_blank(),

    panel.grid.major.x =
      element_line(
        colour = "#E6E6E6",
        linewidth = 0.25
      )
  )

# ==================================================
# Panel B: Peptide size classes
# ==================================================

sizes <- load_table(
  "peptide_size_classes.csv"
)

sizes$size_class <- factor(

  sizes$size_class,

  levels = SIZE_LEVELS
)

size_labels <- setNames(

  paste0(
    sizes$size_class,
    "\n",
    sizes$length_interval
  ),

  as.character(
    sizes$size_class
  )
)

p_sizes <- ggplot(

  sizes,

  aes(
    x = size_class,
    y = count
  )

) +

  geom_col(

    fill = BLUE,

    width = 0.7
  ) +

  geom_text(

    aes(
      label = count_percentage(
        count,
        percentage
      )
    ),

    vjust = -0.25,

    size = 2.5,

    lineheight = 0.95
  ) +

  scale_x_discrete(

    labels = size_labels,

    drop = FALSE
  ) +

  scale_y_continuous(

    labels = comma,

    expand = expansion(
      mult = c(0, 0.20)
    )
  ) +

  labs(

    title = "Peptide size classes",

    x = "Sequence length (amino acids)",

    y = "Number of peptides"
  )

# ==================================================
# Panel C: Structural classes
# ==================================================

classes <- load_table(
  "structural_classes.csv"
)

classes$structural_class <- factor(

  classes$structural_class,

  levels = rev(CLASS_LEVELS)
)

p_classes <- ggplot(

  classes,

  aes(
    x = count,
    y = structural_class,
    fill = structural_class
  )

) +

  geom_col(
    width = 0.65
  ) +

  geom_text(

    aes(
      label = paste0(

        comma(count),

        " (",

        sprintf("%.1f", percentage),

        "%)"
      )
    ),

    hjust = -0.1,

    size = 2.7
  ) +

  scale_fill_manual(
    values = CLASS_COLORS
  ) +

  scale_y_discrete(

    labels = c(

      "Unmodified backbone" =
        "Unmodified",

      "Terminally modified backbone" =
        "Terminally modified",

      "Disulfide-containing" =
        "Disulfide-containing"
    )
  ) +

  scale_x_continuous(

    labels = comma,

    expand = expansion(
      mult = c(0, 0.42)
    )
  ) +

  labs(

    title = "Structural classes",

    x = "Number of peptides",

    y = NULL
  ) +

  theme(

    panel.grid.major.y =
      element_blank(),

    panel.grid.major.x =
      element_line(
        colour = "#E6E6E6",
        linewidth = 0.25
      )
  )

# ==================================================
# Panel D: MIC observations per peptide
# ==================================================

coverage <- load_table(
  "observations_per_peptide.csv"
)

coverage$mic_observation_count <-
  as.integer(
    coverage$mic_observation_count
  )

coverage_positive <- coverage[
  coverage$count > 0,
]

p_coverage <- ggplot(

  coverage_positive,

  aes(
    x = mic_observation_count,
    y = count
  )

) +

  geom_segment(

    aes(
      xend = mic_observation_count,
      y = 1,
      yend = count
    ),

    colour = TEAL,

    linewidth = 0.65
  ) +

  geom_point(

    colour = TEAL,

    size = 1.2
  ) +

  scale_y_log10(

    labels = comma,

    expand = expansion(
      mult = c(0.04, 0.08)
    )
  ) +

  labs(

    title = "Experimental coverage",

    subtitle = paste0(

      comma(SUMMARY$mic_observations),

      " observations | ",

      SUMMARY$bacterial_species,

      " bacterial species"
    ),

    x = "MIC observations per peptide",

    y = "Number of peptides (log scale)"
  )

# ==================================================
# Combine main publication figure
# ==================================================

p_overview <- (

  (p_flow | p_sizes) /

  (p_classes | p_coverage)

) +

  plot_annotation(
    tag_levels = "A"
  )

save_figure(

  p_overview,

  "dataset_overview_v1",

  width = 8.5,

  height = 6.0
)

# ==================================================
# SUPPLEMENTARY FIGURE
# Panel A: Complete sequence-length distribution
# ==================================================

lengths <- load_table(
  "sequence_lengths.csv"
)

lengths$sequence_length <-
  as.integer(
    lengths$sequence_length
  )

median_length <-
  SUMMARY$sequence_length$median

p_length <- ggplot(

  lengths,

  aes(
    x = sequence_length,
    y = count
  )

) +

  geom_col(

    fill = BLUE,

    width = 0.9
  ) +

  geom_vline(

    xintercept = median_length,

    linetype = "dashed",

    colour = DARK,

    linewidth = 0.5
  ) +

  scale_x_continuous(

    breaks = seq(
      0,
      ceiling(max(lengths$sequence_length) / 20) * 20,
      by = 20
    ),

    limits = c(
      0,
      max(lengths$sequence_length) + 1
    ),

    expand = expansion(mult = 0)
  ) +

  scale_y_continuous(

    labels = comma,

    expand = expansion(
      mult = c(0, 0.08)
    )
  ) +

  labs(

    title = "Sequence length distribution",

    subtitle = paste0(

      "Median: ",

      median_length,

      " aa | Mean: ",

      sprintf(
        "%.1f",
        SUMMARY$sequence_length$mean
      ),

      " aa"
    ),

    x = "Sequence length (amino acids)",

    y = "Number of peptides"
  )

# ==================================================
# Panel B: Terminal modifications
# ==================================================

terminal <- load_table(
  "terminal_modifications.csv"
)

p_terminal <- horizontal_counts(

  terminal,

  category_column = "terminal_modification",

  count_column = "count",

  x_label = "Number of peptides",

  title = "Terminal modifications",

  color = TEAL
)

# ==================================================
# Panel C: Disulfide connectivity
# ==================================================

disulfide <- load_table(
  "disulfide_bond_counts.csv"
)

disulfide$disulfide_bond_count <-
  as.integer(
    disulfide$disulfide_bond_count
  )

p_disulfide <- ggplot(

  disulfide,

  aes(

    x = factor(disulfide_bond_count),

    y = count
  )

) +

  geom_col(

    fill = GOLD,

    width = 0.65
  ) +

  geom_text(

    aes(
      label = comma(count)
    ),

    vjust = -0.3,

    size = 2.8
  ) +

  scale_y_continuous(

    labels = comma,

    expand = expansion(
      mult = c(0, 0.13)
    )
  ) +

  labs(

    title = "Disulfide connectivity",

    subtitle = paste0(

      comma(
        SUMMARY$peptides_with_disulfide_bonds
      ),

      " disulfide-containing peptides"
    ),

    x = "Disulfide bonds per peptide",

    y = "Number of peptides"
  )

# ==================================================
# Panel D: MIC distribution
# ==================================================

mic <- load_table(
  "mic_distribution.csv"
)

p_mic <- ggplot(mic) +

  geom_rect(

    aes(

      xmin = bin_left,

      xmax = bin_right,

      ymin = 0,

      ymax = count
    ),

    fill = BLUE,

    colour = "white",

    linewidth = 0.15
  ) +

  geom_vline(

    xintercept =
      SUMMARY$log10_mic_ug_ml$median,

    colour = DARK,

    linetype = "dashed",

    linewidth = 0.5
  ) +

  scale_y_continuous(

    labels = comma,

    expand = expansion(
      mult = c(0, 0.08)
    )
  ) +

  labs(

    title = "MIC distribution",

    subtitle = paste0(

      "Median: ",

      sprintf(
        "%.2f",
        SUMMARY$log10_mic_ug_ml$median
      )
    ),

    x = expression(
      log[10](
        MIC / (mu * g ~ mL^{-1})
      )
    ),

    y = "Number of observations"
  )

# ==================================================
# Panel E: Bacterial species
# ==================================================

species <- load_table(
  "species_distribution.csv"
)

species <- species[
  order(-species$count, species$species),
]

top_species <- head(
  species, 15
)

p_species <- horizontal_counts(

  top_species,

  category_column = "species",

  count_column = "count",

  x_label = "Number of MIC observations",

  title = "Most frequent bacterial species",

  color = TEAL

) +

  theme(

    axis.text.y = element_text(

      face = "italic",

      size = 7
    )
  )

# ==================================================
# Panel F: Gram classification
# ==================================================

gram <- load_table(
  "gram_distribution.csv"
)

p_gram <- horizontal_counts(

  gram,

  category_column = "gram",

  count_column = "count",

  x_label = "Number of MIC observations",

  title = "Gram classification",

  color = PURPLE
)

# ==================================================
# Combine supplementary figure
# ==================================================

p_supplementary <- (

  (p_length | p_terminal) /

  (p_disulfide | p_mic) /

  (p_species | p_gram)

) +

  plot_layout(
    heights = c(1, 1, 1.6)
  ) +

  plot_annotation(
    tag_levels = "A"
  )

save_figure(

  p_supplementary,

  "dataset_supplementary_v1",

  width = 9.5,

  height = 10.5
)

# ==================================================
# Standalone publication figures
# ==================================================

save_figure(

  p_sizes,

  "peptide_size_classes",

  width = 6.0,

  height = 4.0
)

save_figure(

  p_length,

  "peptide_length_distribution",

  width = 6.0,

  height = 4.0
)

save_figure(

  p_classes,

  "structural_classes",

  width = 6.5,

  height = 3.5
)

save_figure(

  p_terminal,

  "terminal_modifications",

  width = 6.0,

  height = 3.8
)

save_figure(

  p_disulfide,

  "disulfide_distribution",

  width = 6.0,

  height = 4.0
)

save_figure(

  p_coverage,

  "observations_per_peptide",

  width = 6.0,

  height = 4.0
)

save_figure(

  p_mic,

  "mic_distribution",

  width = 6.0,

  height = 4.0
)

save_figure(

  p_species,

  "species_distribution",

  width = 7.0,

  height = 6.0
)

save_figure(

  p_gram,

  "gram_distribution",

  width = 6.0,

  height = 3.8
)

# ==================================================
# Figure provenance
# ==================================================

figure_names <- c(

  "dataset_overview_v1",

  "dataset_supplementary_v1",

  "peptide_size_classes",

  "peptide_length_distribution",

  "structural_classes",

  "terminal_modifications",

  "disulfide_distribution",

  "observations_per_peptide",

  "mic_distribution",

  "species_distribution",

  "gram_distribution"
)

figure_files <- unlist(

  lapply(

    figure_names,

    function(name) {

      file.path(

        OUTPUT,

        paste0(
          name,
          ".",
          c("pdf", "svg", "png")
        )
      )
    }
  )
)

stopifnot(

  length(figure_files) == 33,

  all(file.exists(figure_files)),

  all(file.info(figure_files)$size > 0)
)

checksums <- vapply(
  figure_files,
  sha256,
  ""
)

writeLines(

  paste(
    checksums,
    basename(figure_files),
    sep = "  "
  ),

  file.path(
    OUTPUT,
    "SHA256SUMS"
  )
)

writeLines(

  capture.output(sessionInfo()),

  file.path(
    STATS,
    "R_plotting_session_info.txt"
  )
)

# ==================================================
# Final summary
# ==================================================

cat("\n===== FIGURE GENERATION SUMMARY =====\n")

cat(
  "Peptides:",
  SUMMARY$peptide_count,
  "\n"
)

cat(
  "MIC observations:",
  SUMMARY$mic_observations,
  "\n"
)

cat(
  "Bacterial species:",
  SUMMARY$bacterial_species,
  "\n"
)

cat(
  "Figures:",
  length(figure_names),
  "\n"
)

cat(
  "Exported files:",
  length(figure_files),
  "\n"
)

cat(
  "DFT final QC:",
  SUMMARY$dft_final_qc_status,
  "\n"
)

cat(
  "Output:",
  OUTPUT,
  "\n"
)

cat("\nDATASET_FIGURE_GENERATION: PASS\n")
