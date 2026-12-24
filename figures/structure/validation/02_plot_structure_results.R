library(ggplot2)
library(patchwork)
library(jsonlite)

stopifnot(requireNamespace("svglite", quietly = TRUE))

OUT <- Sys.getenv(
  "AMP_STRUCTURE_FIGURE_DIR",
  unset = "figures/structure/validation"
)
DATA <- file.path(OUT, "data")

# ==================================================
# Colors
# ==================================================

BLUE   <- "#4477AA"
TEAL   <- "#228833"
GOLD   <- "#CCBB44"
PURPLE <- "#AA3377"
DARK   <- "#333333"
GREY   <- "#999999"

MODEL_COLORS <- c(
  "Global Mean" = DARK,
  "GNN" = BLUE,
  "EGNN" = TEAL,
  "Ensemble" = PURPLE
)

STAGE_COLORS <- c(
  "Standard" = GREY,
  "Optimized" = BLUE,
  "Seed Ensemble" = PURPLE
)

# ==================================================
# Input integrity
# ==================================================

sha256 <- function(path) {

  result <- system2(
    "sha256sum",
    shQuote(path),
    stdout = TRUE
  )

  strsplit(result[1], "\\s+")[[1]][1]
}

for (line in readLines(file.path(DATA, "SHA256SUMS"))) {

  parts <- strsplit(
    line, "  ", fixed = TRUE
  )[[1]]

  stopifnot(
    sha256(file.path(DATA, parts[2])) == parts[1]
  )
}

manifest <- fromJSON(
  file.path(DATA, "selection_manifest.json")
)

stopifnot(
  manifest$status == "PASS",
  manifest$model_count == 13,
  manifest$validation_observations == 3467,
  manifest$validation_peptides == 898,
  manifest$validation_homology_clusters == 336,
  !manifest$test_evaluated
)

read_data <- function(name) {
  read.csv(
    file.path(DATA, name),
    stringsAsFactors = FALSE,
    na.strings = c("", "NA")
  )
}

performance <- read_data(
  "structure_validation_metrics.csv"
)

bootstrap <- read_data(
  "structure_bootstrap_ci.csv"
)

bootstrap_manifest <- fromJSON(
  file.path(DATA, "bootstrap_manifest.json")
)

stopifnot(
  bootstrap_manifest$status == "PASS",
  bootstrap_manifest$evaluation_split == "validation",
  !bootstrap_manifest$test_evaluated,
  bootstrap_manifest$homology_clusters == 336,
  bootstrap_manifest$bootstrap_replicates == 2000,
  bootstrap_manifest$confidence_level == 0.95,
  bootstrap_manifest$paired_resampling,
  !bootstrap_manifest$models_refitted,

  nrow(bootstrap) == 52,

  !anyDuplicated(
    bootstrap[c("model_id", "metric")]
  ),

  all(
    bootstrap$valid_replicates[
      !(bootstrap$model_id == "G0" &
        bootstrap$metric == "spearman")
    ] == 2000
  )
)

optimization <- read_data(
  "structure_optimization.csv"
)

coefficients <- read_data(
  "stacking_coefficients.csv"
)

alpha <- read_data(
  "stacking_alpha_search.csv"
)

stopifnot(
  nrow(performance) == 13,
  nrow(optimization) == 21,
  nrow(coefficients) == 7,
  nrow(alpha) == 12,

  !anyDuplicated(performance$model_id),

  setequal(
    performance$model_id,
    paste0("G", 0:12)
  ),

  all(table(optimization$model_id) == 3),

  is.na(
    performance$spearman[
      performance$model_id == "G0"
    ]
  )
)

performance$model_id <- factor(
  performance$model_id,
  levels = paste0("G", 0:12)
)

performance$model_group <- factor(
  performance$model_group,
  levels = names(MODEL_COLORS)
)

optimization$model_id <- factor(
  optimization$model_id,
  levels = paste0("G", 1:7)
)

optimization$evaluation <- factor(
  optimization$evaluation,
  levels = c(
    "standard",
    "optimized",
    "optimized_ensemble"
  ),
  labels = c(
    "Standard",
    "Optimized",
    "Seed Ensemble"
  )
)

stopifnot(
  !anyNA(performance$model_group),
  !anyNA(optimization$evaluation)
)

cat("STRUCTURE_FIGURE_INPUT_INTEGRITY: PASS\n")

# ==================================================
# Publication theme
# ==================================================

theme_set(
  theme_classic(
    base_size = 10,
    base_family = "sans"
  ) +
    theme(
      plot.title = element_text(size = 11),

      plot.subtitle = element_text(
        size = 8,
        colour = DARK,
        margin = margin(b = 7)
      ),

      plot.tag = element_text(size = 16),

      axis.title = element_text(size = 10),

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

      legend.title = element_text(size = 9),
      legend.text = element_text(size = 8),

      plot.margin = margin(7, 9, 7, 7)
    )
)

CAPTION_THEME <- theme(
  plot.caption = element_text(
    size = 8,
    colour = DARK,
    hjust = 0,
    lineheight = 1.15,
    margin = margin(t = 12)
  )
)

reference <- performance[
  performance$model_id == "G0",
]

MODEL_LABELS <- setNames(
  paste(
    as.character(performance$model_id),
    performance$model_name,
    sep = " - "
  ),
  as.character(performance$model_id)
)

model_labels <- function(x) {
  unname(MODEL_LABELS[as.character(x)])
}

# ==================================================
# FIGURE A
# Structure model performance
# ==================================================

performance_plot <- function(
  metric,
  title,
  y_label
) {

  dat <- performance

  ci <- bootstrap[
    bootstrap$metric == metric,
  ]

  idx <- match(
    as.character(dat$model_id),
    ci$model_id
  )

  stopifnot(
    nrow(ci) == 13,
    !anyNA(idx)
  )

  dat$value <- ci$estimate[idx]
  dat$lower <- ci$ci_lower[idx]
  dat$upper <- ci$ci_upper[idx]

  ref <- dat$value[
    dat$model_id == "G0"
  ]

  valid <- dat[is.finite(dat$value), ]

  stopifnot(
    all(is.finite(valid$lower)),
    all(is.finite(valid$upper)),
    all(valid$lower <= valid$upper)
  )

  p <- ggplot(
    valid,
    aes(
      x = model_id,
      y = value,
      fill = model_group
    )
  ) +
    geom_col(
      width = 0.72
    ) +

    geom_errorbar(
      aes(
        ymin = lower,
        ymax = upper
      ),
      width = 0.28,
      linewidth = 0.5,
      colour = "#999999",
      show.legend = FALSE
    ) +

    geom_point(
      shape = 21,
      size = 2,
      stroke = 0.35,
      fill = "#DDDDDD",
      colour = "#777777",
      show.legend = FALSE
    )

  if (is.finite(ref)) {

    p <- p +
      geom_hline(
        yintercept = ref,
        colour = GREY,
        linetype = "dashed",
        linewidth = 0.4
      )

  } else {

    p <- p +
      annotate(
        "text",
        x = "G0",
        y = 0.018,
        label = "N/A",
        colour = GREY,
        size = 2.4
      )
  }

  p +
    geom_hline(
      yintercept = 0,
      linewidth = 0.3,
      colour = DARK
    ) +

    scale_fill_manual(
      values = MODEL_COLORS,
      name = "Model family",
      drop = FALSE
    ) +

    scale_x_discrete(
      limits = rev(paste0("G", 0:12)),
      labels = model_labels,
      drop = FALSE
    ) +

    coord_flip() +

    scale_y_continuous(
      expand = expansion(
        mult = c(0.02, 0.10)
      )
    ) +

    labs(
      title = title,
      x = NULL,
      y = y_label
    ) +

    theme(
      axis.text.x = element_text(
        angle = 0,
        size = 8
      ),
      axis.text.y = element_text(
        size = 8
      ),
      panel.grid.major.y = element_blank(),
      panel.grid.major.x = element_line(
        colour = "#E6E6E6",
        linewidth = 0.25
      )
    )
}

p_mae <- performance_plot(
  "mae",
  "Mean absolute error",
  expression(MAE~(log[10]*MIC))
)

p_rmse <- performance_plot(
  "rmse",
  "Root mean squared error",
  expression(RMSE~(log[10]*MIC))
)

p_r2 <- performance_plot(
  "r2",
  "Coefficient of determination",
  expression(R^2)
)

p_spearman <- performance_plot(
  "spearman",
  "Spearman rank correlation",
  expression(Spearman~rho)
)

figure_A <- (
  (p_mae | (p_rmse + guides(fill = "none"))) /
  ((p_r2 + guides(fill = "none")) |
   (p_spearman + guides(fill = "none")))
) +

  plot_layout(guides = "collect") +

  plot_annotation(
    tag_levels = "a",

    caption = paste0(
      "Homology60 validation set: 3,467 MIC ",
      "observations from 898 peptides ",
      "and 336 homology clusters.\n",

      "Bars and points: full-validation point estimates; ",
      "error bars: 95% homology-cluster bootstrap ",
      "confidence intervals (2,000 paired resamples).\n",

      "Intervals are conditional on the fitted ",
      "and previously selected models.\n",

      "G0: global mean (identical to S0); ",
      "G1-G7: optimized graph models using seed-averaged predictions.\n",

      "G8-G10: equal-weight ensembles; ",
      "G11: homology-grouped out-of-fold ensemble selection; ",
      "G12: nested homology-grouped out-of-fold ridge stacking.\n",

      "Base-model hyperparameters were previously ",
      "selected on the same validation set. ",
      "The test set was not evaluated."
    ),

    theme = CAPTION_THEME
  ) &

  theme(
    legend.position = "bottom",
    legend.direction = "horizontal"
  )

# ==================================================
# FIGURE B
# Hyperparameter optimization and seed ensembles
# ==================================================

optimization_plot <- function(
  metric,
  title,
  y_label
) {

  dat <- optimization

  dat$value <- dat[[metric]]
  dat$sd <- dat[[paste0(metric, "_sd")]]

  dat$lower <- dat$value - dat$sd
  dat$upper <- dat$value + dat$sd

  offsets <- c(
    "Standard" = -0.22,
    "Optimized" = 0,
    "Seed Ensemble" = 0.22
  )

  dat$x_position <- as.integer(dat$model_id) +
    offsets[as.character(dat$evaluation)]

  error_data <- dat[
    !is.na(dat$sd) & dat$sd > 0,
  ]

  ggplot(
    dat,
    aes(
      x = x_position,
      y = value,
      colour = evaluation,
      group = evaluation
    )
  ) +

    geom_errorbar(
      data = error_data,

      aes(
        ymin = lower,
        ymax = upper
      ),

      width = 0.10,
      linewidth = 0.4,
      show.legend = FALSE
    ) +

    geom_point(
      shape = 16,
      size = 2
    ) +

    scale_colour_manual(
      values = STAGE_COLORS,
      name = "Evaluation"
    ) +

    scale_x_continuous(
      breaks = 1:7,
      labels = paste0("G", 1:7),
      limits = c(0.5, 7.5),
      expand = expansion(mult = 0)
    ) +

    scale_y_continuous(
      expand = expansion(
        mult = c(0.12, 0.12)
      )
    ) +

    labs(
      title = title,
      x = NULL,
      y = y_label
    ) +

    theme(
      axis.text.x = element_text(size = 8),
      axis.text.y = element_text(size = 8),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(
        colour = "#E6E6E6",
        linewidth = 0.25
      )
    )
}

b_mae <- optimization_plot(
  "mae",
  "Mean absolute error",
  expression(MAE~(log[10]*MIC))
)

b_rmse <- optimization_plot(
  "rmse",
  "Root mean squared error",
  expression(RMSE~(log[10]*MIC))
)

b_r2 <- optimization_plot(
  "r2",
  "Coefficient of determination",
  expression(R^2)
)

b_spearman <- optimization_plot(
  "spearman",
  "Spearman rank correlation",
  expression(Spearman~rho)
)

model_key <- wrap_elements(

  full = grid::grobTree(

    grid::textGrob(
      "Model",
      x = grid::unit(0.03, "npc"),
      y = grid::unit(0.68, "npc"),
      just = c("left", "bottom"),

      gp = grid::gpar(
        fontsize = 10,
        fontface = "bold",
        col = DARK
      )
    ),

    grid::textGrob(
      paste(
        model_labels(paste0("G", 1:7)),
        collapse = "\n"
      ),

      x = grid::unit(0.03, "npc"),
      y = grid::unit(0.65, "npc"),
      just = c("left", "top"),

      gp = grid::gpar(
        fontsize = 9,
        lineheight = 1.5,
        col = DARK
      )
    )
  ),

  ignore_tag = TRUE
)

figure_B <- (
  (
    (b_mae | b_rmse) /
    (b_r2 | b_spearman)
  ) | model_key
) +

  plot_layout(
    widths = c(1, 0.30),
    guides = "collect"
  ) +

  plot_annotation(
    tag_levels = "a",

    caption = paste0(
      "All base models evaluated with species ",
      "context on the same validation set.\n",

      "Standard and optimized points: mean ",
      "performance across five seeds for stochastic ",
      "models; error bars: +/- 1 SD.\n",

      "Seed Ensemble: performance of the averaged ",
      "predictions. No seed SD is defined for ",
      "the resulting ensemble metric.\n",

      "Optimized configurations were selected by ",
      "mean validation MAE across five seeds."
    ),

    theme = CAPTION_THEME
  ) &

  theme(
    legend.position = "bottom",
    legend.direction = "horizontal"
  )

# ==================================================
# FIGURE C
# Ridge stacking coefficients and alpha selection
# ==================================================

coefficients$model_id <- factor(
  coefficients$model_id,
  levels = rev(paste0("G", 1:7))
)

coefficients$model_group <- factor(
  coefficients$model_group,
  levels = names(MODEL_COLORS)
)

p_coef <- ggplot(
  coefficients,

  aes(
    x = model_id,
    y = coefficient,
    fill = model_group
  )
) +

  geom_col(
    width = 0.7
  ) +

  geom_hline(
    yintercept = 0,
    colour = DARK,
    linewidth = 0.4
  ) +

  coord_flip() +

  scale_x_discrete(
    labels = model_labels
  ) +

  scale_fill_manual(
    values = MODEL_COLORS,
    name = "Model family"
  ) +

  labs(
    title = "Ridge stacking coefficients",
    subtitle = sprintf(
      "Final alpha = %g; intercept = %.4f",
      manifest$stacking_alpha,
      manifest$stacking_intercept
    ),
    x = NULL,
    y = "Regression coefficient"
  ) +

  theme(
    legend.position = "bottom",
    panel.grid.major.y = element_blank()
  )

selected_alpha <- alpha[
  alpha$alpha == manifest$stacking_alpha,
]

stopifnot(
  nrow(selected_alpha) == 1
)

p_alpha <- ggplot(
  alpha,

  aes(
    x = alpha,
    y = mae
  )
) +

  geom_vline(
    xintercept = manifest$stacking_alpha,
    linetype = "dashed",
    colour = GREY,
    linewidth = 0.4
  ) +

  geom_line(
    colour = BLUE,
    linewidth = 0.55
  ) +

  geom_point(
    colour = BLUE,
    shape = 16,
    size = 2
  ) +

  geom_point(
    data = selected_alpha,
    colour = PURPLE,
    size = 3
  ) +

  annotate(
    "text",

    x = manifest$stacking_alpha / 1.5,
    y = selected_alpha$mae + 0.0005,

    label = sprintf(
      "alpha = %g\nMAE = %.4f",
      manifest$stacking_alpha,
      selected_alpha$mae
    ),

    colour = PURPLE,
    size = 3,
    hjust = 1,
    vjust = -0.5
  ) +

  scale_x_log10(
    breaks = 10^(-4:4),
    labels = function(x) {
      format(x, scientific = TRUE, trim = TRUE)
    }
  ) +

  scale_y_continuous(
    expand = expansion(
      mult = c(0.12, 0.15)
    )
  ) +

  labs(
    title = "Regularization search",
    subtitle = "Homology-grouped cross-validation",
    x = expression(Ridge~alpha),
    y = expression(MAE~(log[10]*MIC))
  ) +

  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

figure_C <- (
  p_coef | p_alpha
) +

  plot_annotation(
    tag_levels = "a",

    caption = paste0(
      "Final ridge coefficients fitted on the full ",
      "validation prediction matrix using alpha = ",
      manifest$stacking_alpha, ".\n",

      "The alpha search uses grouped cross-validation ",
      "on the validation set. The nested grouped ",
      "meta-model OOF estimate is reported in ",
      "the structure performance figure.\n",

      "Coefficients are regression weights and ",
      "should not be interpreted as independent ",
      "measures of feature importance."
    ),

    theme = CAPTION_THEME
  )

# ==================================================
# Export
# ==================================================

save_figure <- function(
  p,
  name,
  width,
  height
) {

  pdf_device <- if (capabilities("cairo")) {
    grDevices::cairo_pdf
  } else {
    grDevices::pdf
  }

  ggsave(
    file.path(OUT, paste0(name, ".pdf")),
    p,
    width = width,
    height = height,
    device = pdf_device,
    bg = "white"
  )

  ggsave(
    file.path(OUT, paste0(name, ".svg")),
    p,
    width = width,
    height = height,
    device = svglite::svglite,
    bg = "white"
  )

  ggsave(
    file.path(OUT, paste0(name, ".png")),
    p,
    width = width,
    height = height,
    dpi = 600,
    bg = "white"
  )

  cat("SAVED:", name, "\n")
}

save_figure(
  figure_A,
  "structure_performance_v2",
  width = 13,
  height = 9.5
)

if ("--performance-only" %in%
    commandArgs(trailingOnly = TRUE)) {

  cat("\nSTRUCTURE_PERFORMANCE_BOOTSTRAP_FIGURE: PASS\n")

  quit(save = "no", status = 0)
}

save_figure(
  figure_B,
  "structure_optimization_v2",
  width = 13,
  height = 8
)

save_figure(
  figure_C,
  "structure_ridge_stacking_v2",
  width = 12,
  height = 6
)

cat("\nALL_STRUCTURE_FIGURES: PASS\n")
