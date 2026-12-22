library(ggplot2)
library(patchwork)
library(jsonlite)

stopifnot(requireNamespace("svglite", quietly = TRUE))

OUT <- "figures/baseline/validation"
DATA <- file.path(OUT, "data")

BLUE  <- "#4477AA"
TEAL  <- "#228833"
GOLD  <- "#CCBB44"
DARK  <- "#333333"
GREY  <- "#999999"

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

checksums <- readLines(file.path(DATA, "SHA256SUMS"))

for (line in checksums) {

  parts <- strsplit(line, "  ", fixed = TRUE)[[1]]

  stopifnot(
    sha256(file.path(DATA, parts[2])) == parts[1]
  )
}

manifest <- fromJSON(
  file.path(DATA, "selection_manifest.json")
)

stopifnot(
  manifest$status == "PASS",
  manifest$variants == 13,
  manifest$selection_metric == "mean_validation_mae",
  !manifest$test_evaluated,
  !manifest$prediction_ensemble_used
)

df <- read.csv(
  file.path(DATA, "optimized_validation.csv"),
  stringsAsFactors = FALSE,
  na.strings = c("", "NA")
)

stopifnot(
  nrow(df) == 13,
  !anyDuplicated(df[c("model", "context")]),
  all(df$validation_observations == 3467)
)

reference <- df[df$model == "mean", ]

stopifnot(nrow(reference) == 1)

df <- df[df$model != "mean", ]

df$deterministic <- (
  tolower(as.character(df$deterministic)) == "true"
)

df$model <- factor(
  df$model,
  levels = c(
    "ridge",
    "kmer",
    "random_forest",
    "xgboost"
  ),
  labels = c(
    "Ridge",
    "k-mer",
    "Random\nForest",
    "XGBoost"
  )
)

df$context <- factor(
  df$context,
  levels = c("none", "gram", "species"),
  labels = c("None", "Gram", "Species")
)

stopifnot(
  nrow(df) == 12,
  all(table(df$model, df$context) == 1),
  sum(df$deterministic) == 6,
  sum(!df$deterministic) == 6
)

cat("BASELINE_FIGURE_INPUT_INTEGRITY: PASS\n")

# ==================================================
# Publication theme
# ==================================================

theme_set(
  theme_classic(base_size = 10, base_family = "sans") +
    theme(
      plot.title = element_text(size = 11),
      plot.subtitle = element_text(
        size = 8,
        colour = DARK,
        margin = margin(b = 7)
      ),
      plot.tag = element_text(size = 16),
      axis.title = element_text(size = 10),
      axis.text = element_text(size = 8, colour = DARK),
      axis.line = element_line(linewidth = 0.35),
      axis.ticks = element_line(linewidth = 0.35),
      panel.grid.major.y = element_line(
        colour = "#E6E6E6",
        linewidth = 0.25
      ),
      legend.title = element_text(size = 9),
      legend.text = element_text(size = 8),
      plot.margin = margin(7, 9, 7, 7)
    )
)

CONTEXT_COLORS <- c(
  "None" = BLUE,
  "Gram" = TEAL,
  "Species" = GOLD
)


# ==================================================
# Metric comparison
# ==================================================


metric_plot <- function(metric, title, y_label) {

  dat <- df

  dat$value <- dat[[paste0(metric, "_mean")]]
  dat$sd <- dat[[paste0(metric, "_sd")]]

  dat$lower <- dat$value - dat$sd
  dat$upper <- dat$value + dat$sd

  stopifnot(
    all(is.finite(dat$value)),
    all(is.finite(dat$sd))
  )

  ref <- reference[[paste0(metric, "_mean")]]

  model_order <- c(
    "Global\nMean",
    "Random\nForest",
    "XGBoost",
    "Ridge",
    "k-mer"
  )

  dodge <- position_dodge(width = 0.65)

  subtitle <- if (is.finite(ref)) {
    sprintf("Global mean baseline = %.4f", ref)
  } else {
    "Global mean baseline: undefined"
  }

  p <- ggplot(
    dat,
    aes(
      x = model,
      y = value,
      colour = context,
      group = context
    )
  )

  if (is.finite(ref)) {

    p <- p +
      geom_hline(
        yintercept = ref,
        linetype = "dashed",
        colour = GREY,
        linewidth = 0.45
      ) +
      annotate(
        "point",
        x = "Global\nMean",
        y = ref,
        colour = DARK,
        shape = 16,
        size = 2.5
      )

  } else {

    p <- p + annotate(
      "text",
      x = "Global\nMean",
      y = mean(range(dat$value)),
      label = "N/A",
      colour = GREY,
      size = 3
    )
  }

  p +
    geom_point(
      position = dodge,
      shape = 16,
      size = 2.3
    ) +
    geom_errorbar(
      data = dat[!dat$deterministic, ],
      aes(ymin = lower, ymax = upper),
      position = dodge,
      width = 0.10,
      linewidth = 0.45,
      show.legend = FALSE
    ) +
    scale_colour_manual(
      values = CONTEXT_COLORS,
      name = "Bacterial context"
    ) +
    scale_x_discrete(
      limits = model_order,
      drop = FALSE
    ) +
    scale_y_continuous(
      expand = expansion(mult = c(0.12, 0.12))
    ) +
    labs(
      title = title,
      subtitle = subtitle,
      x = NULL,
      y = y_label
    )
}

p_mae <- metric_plot(
  "mae",
  "Mean absolute error",
  expression(MAE~(log[10]*MIC))
)

p_rmse <- metric_plot(
  "rmse",
  "Root mean squared error",
  expression(RMSE~(log[10]*MIC))
)

p_r2 <- metric_plot(
  "r2",
  "Coefficient of determination",
  expression(R^2)
)

p_spearman <- metric_plot(
  "spearman",
  "Spearman rank correlation",
  expression(Spearman~rho)
)

# ==================================================
# Supplementary figure
# ==================================================

combined <- (
  (p_mae | p_rmse) /
  (p_r2 | p_spearman)
) +
  plot_layout(
    guides = "collect"
  ) +
  plot_annotation(
    tag_levels = "a",
    caption = paste0(
      "Validation set: 3,467 MIC observations ",
      "from 898 peptides.\n",
      "Points: mean performance across five seeds ",
      "for stochastic models; error bars: +/- 1 SD.\n",
      "Deterministic models: one fitted model. ",
      "Black points and dashed lines: global mean baseline.\n",
      "Hyperparameters were selected separately ",
      "for each model and context."
    ),
    theme = theme(
      plot.caption = element_text(
        size = 8,
        colour = DARK,
        hjust = 0,
        lineheight = 1.15,
        margin = margin(t = 12)
      )
    )
  ) &
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal"
  )

# ==================================================
# Export
# ==================================================

save_figure <- function(p, name, width, height) {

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

save_figure(p_mae, "baseline_mae", 4.5, 3.9)
save_figure(p_rmse, "baseline_rmse", 4.5, 3.9)
save_figure(p_r2, "baseline_r2", 4.5, 3.9)
save_figure(p_spearman, "baseline_spearman", 4.5, 3.9)

save_figure(
  combined,
  "baseline_supplementary_v1",
  width = 8.5,
  height = 7.5
)

cat("BASELINE_SUPPLEMENTARY_FIGURE: PASS\n")
