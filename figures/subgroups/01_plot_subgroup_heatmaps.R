library(ggplot2)
library(jsonlite)

stopifnot(
  requireNamespace("svglite", quietly = TRUE),
  requireNamespace("scales", quietly = TRUE)
)

ROOT <- "figures/subgroups/validation"
DATA <- file.path(ROOT, "data")

DARK <- "#333333"
GREY <- "#E5E5E5"

ERROR_COLORS <- c(
  "#2166AC",
  "#D1E5F0",
  "#F7F7F7",
  "#FDDBC7",
  "#B2182B"
)

IMPROVEMENT_COLORS <- rev(
  ERROR_COLORS
)

# ==================================================
# Input integrity
# ==================================================

sha256 <- function(path) {

  stopifnot(file.exists(path))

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

manifest_path <- file.path(
  DATA,
  "evaluation_manifest.json"
)

manifest <- fromJSON(
  manifest_path
)

stopifnot(
  manifest$status == "PASS",
  manifest$split == "validation",
  !manifest$test_evaluated,
  manifest$n_model_variants == 31,
  manifest$n_observations == 3467,
  manifest$bootstrap_replicates == 2000
)

for (path in names(manifest$output_sha256)) {

  stopifnot(
    sha256(path) ==
      manifest$output_sha256[[path]]
  )
}

prediction_manifest_path <- file.path(
  DATA,
  "prediction_manifest.json"
)

subgroup_manifest_path <- file.path(
  DATA,
  "subgroup_manifest.json"
)

stopifnot(
  sha256(prediction_manifest_path) ==
    manifest$prediction_manifest_sha256,

  sha256(subgroup_manifest_path) ==
    manifest$subgroup_manifest_sha256
)

prediction_manifest <- fromJSON(
  prediction_manifest_path
)

subgroup_manifest <- fromJSON(
  subgroup_manifest_path
)

registry_path <- file.path(
  DATA,
  "model_registry.csv"
)

stopifnot(
  sha256(registry_path) ==
    prediction_manifest$output_sha256[[registry_path]]
)

read_data <- function(path) {

  read.csv(
    path,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    na.strings = c("", "NA")
  )
}

results <- read_data(
  file.path(DATA, "subgroup_metrics.csv")
)

registry <- read_data(
  registry_path
)

stopifnot(
  nrow(results) == manifest$n_result_rows,
  nrow(registry) == 31,
  !anyDuplicated(registry$model_id),

  !anyDuplicated(
    results[
      c("model_id", "dimension", "subgroup")
    ]
  )
)

results$eligible <- (
  tolower(as.character(results$eligible)) == "true"
)

results$plot <- (
  tolower(as.character(results$plot)) == "true"
)

results <- results[
  results$plot,
]

cat("FIGURE_INPUT_INTEGRITY: PASS\n")


# ==================================================
# Dimension labels
# ==================================================

DIMENSION_LABELS <- c(
  overall = "Overall",
  species = "Bacterial species",
  gram_class = "Gram classification",
  peptide_size = "Peptide size",
  structural_class = "Structural class",
  terminal_modification = "Terminal modification",
  disulfide_class = "Disulfide bonds",
  charge_class = "Net charge",
  mic_range = "MIC (ug/mL)",
  identity_class = "Nearest training identity"
)

SIZE_LABELS <- c(
  "S" = "S (1-10)",
  "M" = "M (11-20)",
  "L" = "L (21-30)",
  "XL" = "XL (31-40)",
  "XXL" = "XXL (41-50)",
  ">XXL" = ">XXL (>50)"
)


# ==================================================
# Shared colour scales
# ==================================================

error_limits <- function(metric) {

  values <- results[[metric]]

  values <- values[
    is.finite(values)
  ]

  limits <- c(
    max(0, floor(min(values) * 10) / 10),
    ceiling(max(values) * 10) / 10
  )

  if (limits[1] == limits[2]) {

    limits[2] <- limits[1] + 0.1
  }

  limits
}

relative_values <- abs(
  c(
    results$improvement_vs_global_mean_pct,
    results$improvement_vs_species_ridge_pct
  )
)

relative_values <- relative_values[
  is.finite(relative_values)
]

relative_limit <- max(
  10,
  ceiling(
    unname(
      quantile(relative_values, 0.95)
    ) / 5
  ) * 5
)

SPECS <- list(

  mae = list(
    title = "Mean absolute error",
    legend = "MAE (log10 MIC)",
    limits = error_limits("mae"),
    colors = ERROR_COLORS,
    filename = "subgroup_mae_heatmap",
    relative = FALSE,
    note = ""
  ),

  improvement_vs_global_mean_pct = list(
    title = "Relative MAE improvement vs. Global Mean",
    legend = "MAE improvement (%)",
    limits = c(-relative_limit, relative_limit),
    colors = IMPROVEMENT_COLORS,
    filename = "subgroup_improvement_vs_mean_heatmap",
    relative = TRUE,
    note = paste0(
      "Positive values indicate lower MAE. ",
      "Colour saturation beyond +/-",
      relative_limit,
      "%; numerical values are uncapped."
    )
  ),

  improvement_vs_species_ridge_pct = list(
    title = "Relative MAE improvement vs. Species Ridge",
    legend = "MAE improvement (%)",
    limits = c(-relative_limit, relative_limit),
    colors = IMPROVEMENT_COLORS,
    filename = "subgroup_improvement_vs_ridge_heatmap",
    relative = TRUE,
    note = paste0(
      "Positive values indicate lower MAE. ",
      "Colour saturation beyond +/-",
      relative_limit,
      "%; numerical values are uncapped."
    )
  ),

  rmse = list(
    title = "Root mean squared error",
    legend = "RMSE (log10 MIC)",
    limits = error_limits("rmse"),
    colors = ERROR_COLORS,
    filename = "subgroup_rmse_heatmap",
    relative = FALSE,
    note = ""
  ),

  r2 = list(
    title = "Coefficient of determination",
    legend = "R-squared",
    limits = c(-1, 1),
    colors = IMPROVEMENT_COLORS,
    filename = "subgroup_r2_heatmap",
    relative = FALSE,
    note = paste0(
      "Colour saturation below R-squared = -1; ",
      "numerical values are uncapped."
    )
  ),

  spearman = list(
    title = "Spearman rank correlation",
    legend = "Spearman rho",
    limits = c(-1, 1),
    colors = IMPROVEMENT_COLORS,
    filename = "subgroup_spearman_heatmap",
    relative = FALSE,
    note = ""
  )
)


# ==================================================
# Input-specific text formatting
# ==================================================

format_values <- function(values, relative) {

  labels <- rep(
    "\u2014",
    length(values)
  )

  valid <- is.finite(values)

  if (relative) {

    labels[valid] <- sprintf(
      "%+.1f",
      values[valid]
    )

    labels[
      valid & abs(values) < 0.05
    ] <- "0.0"

  } else {

    labels[valid] <- sprintf(
      "%.2f",
      values[valid]
    )
  }

  large <- valid & abs(values) >= 100

  labels[large] <- formatC(
    values[large],
    format = "g",
    digits = 3
  )

  labels
}


# ==================================================
# Automatic text contrast
# ==================================================

text_contrast <- function(values, spec) {

  colors <- rep(
    GREY,
    length(values)
  )

  valid <- is.finite(values)

  scaled <- scales::rescale(
    pmax(
      spec$limits[1],
      pmin(
        spec$limits[2],
        values[valid]
      )
    ),
    from = spec$limits
  )

  palette <- scales::gradient_n_pal(
    spec$colors
  )

  colors[valid] <- palette(scaled)

  rgb <- grDevices::col2rgb(
    colors
  ) / 255

  linear <- ifelse(
    rgb <= 0.04045,
    rgb / 12.92,
    ((rgb + 0.055) / 1.055)^2.4
  )

  luminance <- (
    0.2126 * linear[1, ] +
    0.7152 * linear[2, ] +
    0.0722 * linear[3, ]
  )

  ifelse(
    luminance > 0.179,
    "#222222",
    "#FFFFFF"
  )
}


# ==================================================
# Heatmap
# ==================================================

make_heatmap <- function(
    family,
    metric,
    dimensions = names(DIMENSION_LABELS)
) {

  spec <- SPECS[[metric]]

  dat <- results[
    results$family == family &
      results$dimension %in% dimensions,
  ]

  models <- registry[
    registry$family == family,
  ]

  model_ids <- models$model_id

  groups <- unique(
    dat[
      c(
        "dimension",
        "dimension_order",
        "subgroup",
        "subgroup_order",
        "n_observations",
        "n_peptides",
        "n_clusters",
        "eligible"
      )
    ]
  )

  groups <- groups[
    order(
      groups$dimension_order,
      groups$subgroup_order
    ),
  ]

  groups$row_key <- paste(
    groups$dimension,
    groups$subgroup,
    sep = "|"
  )

  groups$row_label <- as.character(
    groups$subgroup
  )

  size_rows <- (
    groups$dimension == "peptide_size"
  )

  groups$row_label[size_rows] <- unname(
    SIZE_LABELS[
      groups$subgroup[size_rows]
    ]
  )

  # Mark insufficient support without masking metrics.

  insufficient <- (
    !groups$eligible &
      groups$n_observations > 0
  )

  groups$row_label[insufficient] <- paste0(
    groups$row_label[insufficient],
    " *"
  )

  row_labels <- setNames(
    groups$row_label,
    groups$row_key
  )

  row_levels <- rev(
    groups$row_key
  )

  dimension_levels <- unname(
    DIMENSION_LABELS[dimensions]
  )

  dat$row_key <- factor(
    paste(
      dat$dimension,
      dat$subgroup,
      sep = "|"
    ),
    levels = row_levels
  )

  dat$dimension_label <- factor(
    unname(
      DIMENSION_LABELS[dat$dimension]
    ),
    levels = dimension_levels
  )

  count_ids <- c(
    "count_obs",
    "count_peptides",
    "count_clusters"
  )

  x_levels <- c(
    model_ids,
    count_ids
  )

  short_labels <- c(

    B0  = "B0\nGlobal\nMean",

    B1  = "B1\nRidge\nNone",
    B2  = "B2\nRidge\nGram",
    B3  = "B3\nRidge\nSpecies",

    B4  = "B4\nk-mer Ridge\nNone",
    B5  = "B5\nk-mer Ridge\nGram",
    B6  = "B6\nk-mer Ridge\nSpecies",

    B7  = "B7\nRF\nNone",
    B8  = "B8\nRF\nGram",
    B9  = "B9\nRF\nSpecies",

    B10 = "B10\nXGBoost\nNone",
    B11 = "B11\nXGBoost\nGram",
    B12 = "B12\nXGBoost\nSpecies",

    S0  = "S0\nGlobal\nMean",
    S1  = "S1\nClassical\nRidge",
    S2  = "S2\nk-mer\nRidge",
    S3  = "S3\nRandom\nForest",
    S4  = "S4\nClassical\nXGBoost",

    S5  = "S5\nESM\nRidge",
    S6  = "S6\nESM\nRF",
    S7  = "S7\nESM\nXGBoost",
    S8  = "S8\nESM\nMLP",

    S9  = "S9\nESM+k-mer\nRidge",
    S10 = "S10\nESM+k-mer\nRF",
    S11 = "S11\nESM+k-mer\nXGBoost",
    S12 = "S12\nESM+k-mer\nMLP",

    S13 = "S13\nESM\nEnsemble",
    S14 = "S14\nHybrid\nEnsemble",
    S15 = "S15\nAll-model\nEnsemble",
    S16 = "S16\nSelected\nEnsemble",
    S17 = "S17\nRidge\nStacking"
  )

  model_labels <- setNames(
    vapply(
      seq_along(model_ids),
      function(i) {

        id <- model_ids[i]

        if (id %in% names(short_labels)) {

          return(
            unname(short_labels[id])
          )
        }

        paste(
          c(
            id,
            strwrap(
              models$model_name[i],
              width = 11
            )
          ),
          collapse = "\n"
        )
      },
      character(1)
    ),
    model_ids
  )

  x_labels <- c(
    model_labels,
    count_obs = "\nMIC\nobs.",
    count_peptides = "\nUnique\npeptides",
    count_clusters = "\nHomology\nclusters"
  )

  dat$x <- factor(
    dat$model_id,
    levels = x_levels
  )

  dat$value <- dat[[metric]]

  dat$cell_label <- format_values(
    dat$value,
    spec$relative
  )

  dat$text_color <- text_contrast(
    dat$value,
    spec
  )

  # Sample-size columns.

  counts <- do.call(
    rbind,
    lapply(
      seq_along(count_ids),
      function(i) {

        field <- c(
          "n_observations",
          "n_peptides",
          "n_clusters"
        )[i]

        data.frame(
          row_key = factor(
            groups$row_key,
            levels = row_levels
          ),

          dimension_label = factor(
            unname(
              DIMENSION_LABELS[
                groups$dimension
              ]
            ),
            levels = dimension_levels
          ),

          x = factor(
            count_ids[i],
            levels = x_levels
          ),

          count_label = format(
            groups[[field]],
            big.mark = ",",
            trim = TRUE
          )
        )
      }
    )
  )

  stopifnot(
    nrow(dat) ==
      nrow(groups) * length(model_ids),

    !anyNA(dat$row_key),
    !anyNA(dat$dimension_label)
  )

  family_title <- switch(
    family,
    baseline = "Baseline models",
    sequence = "Sequence models",
    structure = "Structure models",
    quantum = "Quantum models",
    fusion = "Fusion models"
  )

  caption <- paste0(
    "* Limited subgroup support: fewer than ",
    subgroup_manifest$minimum_observations,
    " MIC observations, ",
    subgroup_manifest$minimum_peptides,
    " peptides or ",
    subgroup_manifest$minimum_clusters,
    " homology clusters.\n",
    "Marked values are descriptive; ",
    "grey cells indicate unavailable ",
    "or undefined metrics."
  )

  caption <- paste0(
    caption,
    "\nRF = Random Forest."
  )

  if (family == "baseline") {

    caption <- paste0(
      caption,
      " None, Gram and Species denote bacterial context."
    )
  }

  if (nzchar(spec$note)) {

    caption <- paste0(
      caption,
      "\n",
      spec$note
    )
  }

  p <- ggplot(
    dat,
    aes(
      x = x,
      y = row_key
    )
  ) +

    geom_tile(
      aes(fill = value),
      width = 0.96,
      height = 0.96,
      colour = "white",
      linewidth = 0.2
    ) +

    geom_text(
      aes(
        label = cell_label,
        colour = text_color
      ),
      size = 2.5
    ) +

    geom_text(
      data = counts,
      aes(
        x = x,
        y = row_key,
        label = count_label
      ),
      inherit.aes = FALSE,
      colour = DARK,
      size = 2.5
    ) +

    geom_vline(
      xintercept = length(model_ids) + 0.5,
      colour = "#888888",
      linewidth = 0.35
    ) +

    facet_grid(
      rows = vars(dimension_label),
      scales = "free_y",
      space = "free_y",
      switch = "y"
    ) +

    scale_fill_gradientn(
      colours = spec$colors,
      limits = spec$limits,
      oob = scales::squish,
      na.value = GREY,
      name = spec$legend
    ) +

    scale_colour_identity() +

    scale_x_discrete(
      limits = x_levels,
      labels = x_labels,
      position = "top",
      drop = FALSE
    ) +

    scale_y_discrete(
      labels = row_labels
    ) +

    guides(
      fill = guide_colourbar(
        title.position = "top",
        barwidth = grid::unit(3.2, "in"),
        barheight = grid::unit(0.12, "in")
      )
    ) +

    labs(
      title = spec$title,
      subtitle = paste0(
        family_title,
        " | Homology60 validation set"
      ),
      x = NULL,
      y = NULL,
      caption = caption
    ) +

    theme_minimal(
      base_size = 10,
      base_family = "sans"
    ) +

    theme(

      plot.title.position = "plot",

      plot.caption.position = "plot",

      plot.title = element_text(
        face = "bold",
        size = 12,
        margin = margin(b = 4)
      ),

      plot.subtitle = element_text(
        size = 9,
        colour = DARK,
        margin = margin(b = 10)
      ),

      axis.text.x.top = element_text(
        angle = 0,
        hjust = 0.5,
        vjust = 1,
        size = 7.5,
        lineheight = 0.95,
        colour = DARK,
        margin = margin(b = 5)
      ),

      axis.text.y = element_text(
        size = 8,
        colour = DARK
      ),

      axis.ticks = element_blank(),

      panel.grid = element_blank(),

      panel.spacing.y = grid::unit(
        2,
        "mm"
      ),

      strip.placement = "outside",

      strip.background = element_rect(
        fill = "#F3F3F3",
        colour = NA
      ),

      strip.text.y.left = element_text(
        angle = 0,
        size = 8,
        face = "bold"
      ),

      legend.position = "bottom",

      legend.title = element_text(
        size = 9
      ),

      legend.text = element_text(
        size = 8
      ),

      plot.caption = element_text(
        size = 8,
        colour = DARK,
        hjust = 0,
        lineheight = 1.15
      ),

      plot.margin = margin(
        12, 20, 12, 12
      )
    )

  list(
    plot = p,
    width = 8 + 0.47 * length(model_ids),
    height = 3.2 +
      0.235 * nrow(groups) +
      0.09 * length(dimensions)
  )
}


# ==================================================
# Export
# ==================================================

save_figure <- function(
    figure,
    directory,
    filename
) {

  dir.create(
    directory,
    recursive = TRUE,
    showWarnings = FALSE
  )

  pdf_device <- if (
    capabilities("cairo")
  ) {
    grDevices::cairo_pdf
  } else {
    grDevices::pdf
  }

  paths <- file.path(
    directory,
    paste0(
      filename,
      c(".pdf", ".svg", ".png")
    )
  )

  ggsave(
    filename = paths[1],
    plot = figure$plot,
    width = figure$width,
    height = figure$height,
    units = "in",
    device = pdf_device,
    bg = "white"
  )

  ggsave(
    filename = paths[2],
    plot = figure$plot,
    width = figure$width,
    height = figure$height,
    units = "in",
    device = svglite::svglite,
    bg = "white"
  )

  ggsave(
    filename = paths[3],
    plot = figure$plot,
    width = figure$width,
    height = figure$height,
    units = "in",
    dpi = 400,
    bg = "white"
  )

  stopifnot(
    all(file.exists(paths)),
    all(file.info(paths)$size > 0)
  )

  cat(
    "SAVED:",
    directory,
    filename,
    "\n"
  )

  paths
}


# ==================================================
# Generate all figures
# ==================================================

all_files <- character()

for (family in c("baseline", "sequence")) {

  directory <- file.path(
    ROOT,
    family
  )

  family_files <- character()

  for (metric in names(SPECS)) {

    figure <- make_heatmap(
      family,
      metric
    )

    files <- save_figure(
      figure,
      directory,
      SPECS[[metric]]$filename
    )

    family_files <- c(
      family_files,
      files
    )
  }

  # Additional focused MAE panels for publication.

  species_figure <- make_heatmap(
    family,
    "mae",
    c("overall", "species", "gram_class")
  )

  properties_figure <- make_heatmap(
    family,
    "mae",
    setdiff(
      names(DIMENSION_LABELS),
      c("species", "gram_class")
    )
  )

  family_files <- c(

    family_files,

    save_figure(
      species_figure,
      directory,
      "subgroup_mae_species_heatmap"
    ),

    save_figure(
      properties_figure,
      directory,
      "subgroup_mae_properties_heatmap"
    )
  )

  checksum_paths <- c(
    family_files,
    file.path(
      directory,
      "data/subgroup_metrics.csv"
    )
  )

  writeLines(
    paste(
      vapply(
        checksum_paths,
        sha256,
        character(1)
      ),
      sub(
        paste0(directory, "/"),
        "",
        checksum_paths,
        fixed = TRUE
      ),
      sep = "  "
    ),
    file.path(
      directory,
      "SHA256SUMS"
    )
  )

  all_files <- c(
    all_files,
    family_files
  )
}


# ==================================================
# Figure provenance
# ==================================================

writeLines(
  capture.output(
    sessionInfo()
  ),
  file.path(
    DATA,
    "R_plotting_session_info.txt"
  )
)

plot_manifest <- list(
  status = "PASS",
  split = "validation",
  test_evaluated = FALSE,
  evaluation_manifest_sha256 =
    sha256(manifest_path),
  figure_count = length(all_files) / 3,
  export_file_count = length(all_files),
  color_limits = lapply(
    SPECS,
    function(x) x$limits
  ),
  insufficient_support_masked = FALSE,
  png_dpi = 400,
  output_sha256 = as.list(
    setNames(
      vapply(
        all_files,
        sha256,
        character(1)
      ),
      all_files
    )
  )
)

write_json(
  plot_manifest,
  file.path(
    DATA,
    "plot_manifest.json"
  ),
  pretty = TRUE,
  auto_unbox = TRUE,
  digits = NA
)

cat("\nSUBGROUP_FIGURES: PASS\n")
cat("TEST_NOT_EVALUATED: PASS\n")
