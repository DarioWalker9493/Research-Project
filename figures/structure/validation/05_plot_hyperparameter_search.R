library(ggplot2)
library(jsonlite)

stopifnot(
  requireNamespace("svglite", quietly = TRUE)
)

OUT <- Sys.getenv(
  "AMP_STRUCTURE_FIGURE_DIR",
  unset = "figures/structure/validation"
)
DATA <- file.path(OUT, "data")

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
  file.path(DATA, "hyperparameter_search_manifest.json")
)

stopifnot(
  manifest$status == "PASS",
  manifest$total_configurations == 504,
  manifest$configurations_per_model == 72,
  manifest$seed == 42,
  !manifest$test_evaluated
)

dat <- read.csv(
  file.path(DATA, "structure_hyperparameter_search.csv"),
  stringsAsFactors = FALSE
)

stopifnot(
  nrow(dat) == 504,
  all(table(dat$model_id) == 72),
  sum(dat$best_seed42) == 7,
  sum(dat$final_selected) == 7,
  all(is.finite(dat$mae))
)

# ==================================================
# Figure labels
# ==================================================

BLUE   <- "#4477AA"
TEAL   <- "#228833"
GOLD   <- "#CCBB44"
PURPLE <- "#AA3377"
DARK   <- "#333333"
GREY   <- "#999999"

STAGE_COLORS <- c(
  "Standard" = DARK,
  "Coarse" = BLUE,
  "Fine" = TEAL
)

dat$stage <- factor(
  dat$stage,
  levels = names(STAGE_COLORS)
)

model_ids <- paste0("G", 1:7)

panel_labels <- sapply(model_ids, function(id) {

  d <- dat[dat$model_id == id, ]

  paste0(
    id, " - ", unique(d$model_name),
    "\nSeed-42 best: ",
    d$config_id[d$best_seed42 == 1],
    "; Final: ",
    d$config_id[d$final_selected == 1]
  )
})

dat$panel <- factor(
  panel_labels[dat$model_id],
  levels = unname(panel_labels)
)

standard <- dat[dat$stage == "Standard", ]

best <- dat[dat$best_seed42 == 1, ]

selected <- dat[dat$final_selected == 1, ]

# ==================================================
# Publication theme
# ==================================================

theme_set(
  theme_classic(
    base_size = 10,
    base_family = "sans"
  ) +
  theme(
    axis.title = element_text(size = 10),

    axis.text = element_text(
      size = 8,
      colour = DARK
    ),

    axis.line = element_line(linewidth = 0.35),
    axis.ticks = element_line(linewidth = 0.35),

    panel.grid.major.y = element_line(
      colour = "#E6E6E6",
      linewidth = 0.25
    ),

    strip.background = element_blank(),

    strip.text = element_text(
      size = 10,
      hjust = 0,
      lineheight = 1.15
    ),

    panel.spacing = grid::unit(1.2, "lines"),

    legend.position = "bottom",
    legend.box = "vertical",
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 8),

    plot.caption = element_text(
      size = 8,
      colour = DARK,
      hjust = 0,
      lineheight = 1.15,
      margin = margin(t = 12)
    ),

    plot.margin = margin(9, 12, 9, 9)
  )
)

# ==================================================
# Hyperparameter search
# ==================================================

figure <- ggplot(
  dat,
  aes(
    x = position,
    y = mae
  )
) +

  geom_hline(
    data = standard,
    aes(yintercept = mae),
    colour = GREY,
    linetype = "dashed",
    linewidth = 0.4
  ) +

  geom_vline(
    xintercept = 47.5,
    colour = "#BBBBBB",
    linetype = "dotted",
    linewidth = 0.4
  ) +

  geom_point(
    aes(colour = stage),
    size = 1.7,
    alpha = 0.85
  ) +

  geom_point(
    data = best,
    aes(shape = "Best seed-42 configuration"),
    colour = DARK,
    fill = GOLD,
    size = 3,
    stroke = 0.45
  ) +

  geom_point(
    data = selected,
    aes(shape = "Final five-seed selection"),
    colour = PURPLE,
    size = 4.4,
    stroke = 0.9
  ) +

  scale_colour_manual(
    values = STAGE_COLORS,
    name = "Search stage"
  ) +

  scale_shape_manual(
    name = "Model selection",
    values = c(
      "Best seed-42 configuration" = 23,
      "Final five-seed selection" = 1
    ),
    breaks = c(
      "Best seed-42 configuration",
      "Final five-seed selection"
    )
  ) +

  guides(
    shape = guide_legend(
      override.aes = list(
        colour = c(DARK, PURPLE),
        fill = c(GOLD, NA),
        size = c(3, 4)
      )
    )
  ) +

  scale_x_continuous(
    breaks = c(0, 12, 24, 36, 47, 59, 71),
    labels = c(
      "C000", "C012", "C024", "C036",
      "C047", "F012", "F024"
    )
  ) +

  facet_wrap(
    ~ panel,
    ncol = 2
  ) +

  labs(
    x = "Hyperparameter configuration",
    y = expression("Validation MAE (" * log[10] * "MIC)"),

    caption = paste0(
      "Homology60 validation set: 3,467 MIC observations from ",
      "898 peptides. All plotted MAEs correspond to seed 42.\n",
      "Each architecture was evaluated with 72 configurations: ",
      "one standard, 47 additional coarse and 24 fine configurations.\n",
      "Dashed horizontal lines indicate standard performance; ",
      "dotted vertical lines separate coarse and fine search stages.\n",
      "Diamonds indicate the best single-seed configurations. ",
      "Magenta circles indicate the final configurations selected ",
      "by five-seed mean validation MAE.\n",
      "The test set was not evaluated."
    )
  )

# ==================================================
# Export
# ==================================================

NAME <- "structure_hyperparameter_search_v2"

pdf_device <- if (capabilities("cairo")) {
  grDevices::cairo_pdf
} else {
  grDevices::pdf
}

ggsave(
  file.path(OUT, paste0(NAME, ".pdf")),
  figure,
  width = 13,
  height = 13,
  device = pdf_device,
  bg = "white"
)

ggsave(
  file.path(OUT, paste0(NAME, ".svg")),
  figure,
  width = 13,
  height = 13,
  device = svglite::svglite,
  bg = "white"
)

ggsave(
  file.path(OUT, paste0(NAME, ".png")),
  figure,
  width = 13,
  height = 13,
  dpi = 600,
  bg = "white"
)

cat("ALL_504_CONFIGURATIONS: PASS\n")
cat("STRUCTURE_HYPERPARAMETER_SEARCH_FIGURE: PASS\n")
