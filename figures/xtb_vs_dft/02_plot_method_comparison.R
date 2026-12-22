library(ggplot2)
library(patchwork)
library(jsonlite)

stopifnot(requireNamespace("svglite", quietly = TRUE))

OUT <- "figures/xtb_vs_dft"
DATA <- file.path(OUT, "data")

BLUE   <- "#4477AA"
TEAL   <- "#228833"
GOLD   <- "#CCBB44"
PURPLE <- "#AA3377"
DARK   <- "#333333"
GREY   <- "#999999"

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

release <- fromJSON(file.path(DATA, "summary.json"))

stopifnot(
  release$status == "PASS",
  release$population == 8982,
  release$geometry_match == "PASS"
)

for (name in names(release$output_sha256)) {
  stopifnot(
    sha256(file.path(DATA, name)) ==
      release$output_sha256[[name]]
  )
}

read_data <- function(name) {
  read.csv(
    file.path(DATA, name),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

df <- read_data("paired_molecular_properties.csv")
stats <- read_data("method_comparison_statistics.csv")
orb <- read_data("frontier_orbital_comparison.csv")

stopifnot(
  nrow(df) == 8982,
  !anyDuplicated(df$peptide_id),
  nrow(orb) == 88
)

cat("COMPARISON_INPUT_INTEGRITY: PASS\n")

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
      legend.title = element_text(size = 8),
      legend.text = element_text(size = 7),
      plot.margin = margin(6, 7, 6, 6)
    )
)

save_figure <- function(p, name, width = 4.5, height = 3.9) {

  pdf_device <- if (capabilities("cairo")) {
    grDevices::cairo_pdf
  } else {
    grDevices::pdf
  }

  ggsave(
    file.path(OUT, paste0(name, ".pdf")),
    p, width = width, height = height,
    device = pdf_device, bg = "white"
  )

  ggsave(
    file.path(OUT, paste0(name, ".svg")),
    p, width = width, height = height,
    device = svglite::svglite, bg = "white"
  )

  ggsave(
    file.path(OUT, paste0(name, ".png")),
    p, width = width, height = height,
    dpi = 600, bg = "white"
  )

  cat("SAVED:", name, "\n")
}

primary <- c(
  "homo_eV",
  "lumo_eV",
  "homo_lumo_gap_eV",
  "dipole_magnitude_D"
)

titles <- c(
  "HOMO energy",
  "LUMO energy",
  "HOMO–LUMO gap",
  "Dipole moment"
)

units <- c("eV", "eV", "eV", "D")

# ==================================================
# Panels A–D: Paired method comparison
# ==================================================

make_comparison <- function(descriptor, title, unit,
                            parity = FALSE) {

  z <- data.frame(
    dft = df[[paste0("dft_", descriptor)]],
    xtb = df[[paste0("xtb_", descriptor)]]
  )

  stopifnot(all(is.finite(as.matrix(z))))

  s <- stats[
    stats$group_type == "All" &
      stats$descriptor == descriptor,
  ]

  stopifnot(
    nrow(s) == 1,
    s$n == nrow(z),
    abs(cor(z$dft, z$xtb) - s$pearson_r) < 1e-8,
    abs(
      cor(z$dft, z$xtb, method = "spearman") -
        s$spearman_rho
    ) < 1e-8
  )

  is_dipole <- descriptor == "dipole_magnitude_D"

  log_axis <- (
    is_dipole &&
      all(z$dft > 0) &&
      all(z$xtb > 0)
  )

  overlap <- max(min(z$dft), min(z$xtb)) <=
    min(max(z$dft), max(z$xtb))

  subtitle <- sprintf(
    "Pearson r = %.4f | Spearman \u03c1 = %.4f",
    s$pearson_r,
    s$spearman_rho
  )

  if (!parity && !overlap) {
    subtitle <- paste0(
      subtitle,
      "\nIdentity line outside close-up range"
    )
  }

  if (log_axis) {
    subtitle <- paste0(
      subtitle,
      "\nCorrelations calculated on original values"
    )
  }

  p <- ggplot(z, aes(dft, xtb)) +

    geom_bin_2d(bins = 65) +

    geom_abline(
      slope = 1,
      intercept = 0,
      colour = DARK,
      linetype = "dashed",
      linewidth = 0.5
    ) +

    scale_fill_gradientn(
      colours = c(
        "#DCEAF3",
        "#76ACD3",
        "#377CB1",
        "#184E79",
        "#082D4D"
      ),
      trans = "log10",
      name = "Count"
    ) +

    labs(
      title = title,
      subtitle = subtitle,
      x = paste0("DFT (", unit, ")"),
      y = paste0("GFN2-xTB (", unit, ")")
    ) +

    theme(panel.grid = element_blank())

  if (!is_dipole) {
    p <- p + geom_smooth(
      method = "lm",
      formula = y ~ x,
      se = FALSE,
      colour = PURPLE,
      linewidth = 0.65
    )
  }

  if (log_axis) {

    breaks <- c(1, 5, 20, 100, 500, 2000)

    p <- p +
      scale_x_log10(breaks = breaks) +
      scale_y_log10(breaks = breaks)

    lim <- range(c(z$dft, z$xtb))

    p <- p + coord_fixed(
      xlim = lim,
      ylim = lim
    )

    p <- p + labs(
      x = "DFT (D, log scale)",
      y = "GFN2-xTB (D, log scale)"
    )

  } else if (parity) {

    lim <- range(c(z$dft, z$xtb))

    p <- p + coord_fixed(
      xlim = lim,
      ylim = lim
    )
  }

  p
}

p_homo <- make_comparison(
  primary[1], titles[1], units[1]
)

p_lumo <- make_comparison(
  primary[2], titles[2], units[2]
)

p_gap <- make_comparison(
  primary[3], titles[3], units[3]
)

p_dipole <- make_comparison(
  primary[4], titles[4], units[4]
)

# ==================================================
# Panel E: Frontier orbital correlations
# ==================================================

group_colors <- c(
  "All" = DARK,
  "Unmodified" = BLUE,
  "Terminally modified" = TEAL,
  "Disulfide-containing" = GOLD
)

orb$group <- factor(
  orb$group,
  levels = names(group_colors)
)

orb$orbital_type <- factor(
  ifelse(
    orb$relative_index <= 0,
    "Occupied",
    "Unoccupied"
  ),
  levels = c("Occupied", "Unoccupied")
)

stopifnot(
  !anyNA(orb$group),
  all(is.finite(orb$spearman_rho))
)

rho_min <- min(
  0,
  floor(10 * min(orb$spearman_rho)) / 10
)

p_frontier <- ggplot(
  orb,
  aes(
    relative_index,
    spearman_rho,
    colour = group,
    group = group
  )
) +

  geom_hline(
    yintercept = 0,
    colour = GREY,
    linewidth = 0.3
  ) +

  geom_line(linewidth = 0.7) +

  geom_point(size = 1.2) +

  facet_wrap(
    ~orbital_type,
    scales = "free_x",
    nrow = 1
  ) +

  scale_colour_manual(values = group_colors) +

  scale_x_continuous(
    breaks = function(limits) {
      if (mean(limits) < 0) c(-10, -5, 0) else c(1, 6, 11)
    },
    labels = function(x) {
      unname(c(
        "-10" = "-10",
        "-5" = "-5",
        "0" = "HOMO",
        "1" = "LUMO",
        "6" = "+5",
        "11" = "+10"
      )[as.character(x)])
    },
    expand = expansion(mult = 0.15)
  ) +

  scale_y_continuous(
    limits = c(rho_min, 1),
    breaks = pretty(c(rho_min, 1), 5)
  ) +

  labs(
    title = "Frontier orbital correlations",
    subtitle = "Paired orbital energies at nominal relative positions",
    x = "Relative orbital index",
    y = "Spearman \u03c1",
    colour = NULL
  ) +

  theme(
    strip.background = element_blank(),
    strip.text = element_text(size = 9),
    legend.position = "bottom",
    legend.text = element_text(size = 7),
    panel.spacing = grid::unit(7, "mm")
  ) +

  guides(colour = guide_legend(nrow = 2))

# ==================================================
# Panel F: Descriptor correlation heatmap
# ==================================================

descriptor_labels <- c(
  "homo_eV" = "HOMO",
  "lumo_eV" = "LUMO",
  "homo_lumo_gap_eV" = "Gap",
  "dipole_magnitude_D" = "Dipole",
  "mulliken_min" = "Mulliken min.",
  "mulliken_max" = "Mulliken max.",
  "mulliken_std" = "Mulliken SD",
  "mulliken_abs_mean" = "Mulliken mean |q|",
  "loewdin_min" = "Löwdin min.",
  "loewdin_max" = "Löwdin max.",
  "loewdin_std" = "Löwdin SD",
  "loewdin_abs_mean" = "Löwdin mean |q|"
)

heat <- stats[
  stats$group_type %in% c("All", "Structural class"),
]

stopifnot(nrow(heat) == 48)

heat$descriptor <- factor(
  heat$descriptor,
  levels = rev(names(descriptor_labels))
)

heat$group <- factor(
  heat$group,
  levels = names(group_colors)
)

heat$label <- sprintf("%.2f", heat$spearman_rho)

dipole_rows <- heat$descriptor == "dipole_magnitude_D"

heat$label[dipole_rows] <- ifelse(
  heat$spearman_rho[dipole_rows] >= 0.9995 &
    heat$spearman_rho[dipole_rows] < 1,
  ">0.999",
  sprintf("%.3f", heat$spearman_rho[dipole_rows])
)

heat$label[heat$label == "-0.00"] <- "0.00"

heat$text_colour <- ifelse(
  abs(heat$spearman_rho) > 0.6,
  "white",
  DARK
)

p_heatmap <- ggplot(
  heat,
  aes(group, descriptor, fill = spearman_rho)
) +

  geom_tile(colour = "white", linewidth = 0.4) +

  geom_text(
    aes(label = label, colour = text_colour),
    size = 2.7
  ) +

  scale_colour_identity() +

  scale_fill_gradient2(
    low = PURPLE,
    mid = "#FAFAFA",
    high = BLUE,
    midpoint = 0,
    limits = c(-1, 1),
    name = "\u03c1"
  ) +

  scale_x_discrete(labels = c(
    "All" = "All",
    "Unmodified" = "Unmodified",
    "Terminally modified" = "Terminally\nmodified",
    "Disulfide-containing" = "Disulfide-\ncontaining"
  )) +

  scale_y_discrete(labels = descriptor_labels) +

  labs(
    title = "Electronic descriptor correlations",
    subtitle = "Spearman rank correlations by structural class",
    x = NULL,
    y = NULL
  ) +

  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    axis.text.x = element_text(size = 7),
    axis.text.y = element_text(size = 7.5)
  )

# ==================================================
# Individual and combined main figures
# ==================================================

plots <- list(
  homo_comparison = p_homo,
  lumo_comparison = p_lumo,
  gap_comparison = p_gap,
  dipole_comparison = p_dipole,
  frontier_orbital_correlations = p_frontier,
  descriptor_correlations_by_class = p_heatmap
)

for (name in names(plots)) {
  save_figure(plots[[name]], name)
}

main_figure <- wrap_plots(
  plots,
  ncol = 2,
  nrow = 3,
  byrow = TRUE,
  heights = c(1, 1, 1.25)
) +

  plot_annotation(
    tag_levels = "a",
    caption = paste(
      "n = 8,982 matched peptides.",
      "Dashed line: identity; purple line: linear fit."
    )
  )

save_figure(
  main_figure,
  "xtb_dft_supplementary_v1",
  width = 9,
  height = 11.5
)

# ==================================================
# Additional figure: absolute-scale parity plots
# ==================================================

parity_plots <- lapply(
  seq_along(primary),
  function(i) {
    make_comparison(
      primary[i], titles[i], units[i],
      parity = TRUE
    )
  }
)

parity_figure <- wrap_plots(
  parity_plots, ncol = 2
) +
  plot_annotation(tag_levels = "a")

save_figure(
  parity_figure,
  "xtb_dft_absolute_parity",
  width = 9,
  height = 8
)

# ==================================================
# Additional figures: differences
# ==================================================

make_difference <- function(i, absolute = FALSE) {

  col <- primary[i]

  z <- data.frame(
    delta = df[[paste0("delta_", col)]]
  )

  if (absolute) {
    z$delta <- abs(z$delta)
  }

  s <- stats[
    stats$group_type == "All" &
      stats$descriptor == col,
  ]

  p <- ggplot(z, aes(delta)) +

    geom_histogram(
      bins = 80,
      fill = if (absolute) BLUE else PURPLE,
      colour = "white",
      linewidth = 0.15
    ) +

    labs(
      title = titles[i],
      subtitle = sprintf(
        "MAE = %.3f %s | Bias = %+.3f %s",
        s$mae, units[i],
        s$bias, units[i]
      ),
      x = if (absolute) {
        paste0("Absolute difference (", units[i], ")")
      } else {
        paste0("GFN2-xTB minus DFT (", units[i], ")")
      },
      y = "Peptide count"
    )

  if (!absolute) {
    p <- p + geom_vline(
      xintercept = mean(z$delta),
      colour = DARK,
      linetype = "dashed",
      linewidth = 0.5
    )
  }

  p
}

signed <- lapply(
  seq_along(primary),
  make_difference,
  absolute = FALSE
)

absolute <- lapply(
  seq_along(primary),
  make_difference,
  absolute = TRUE
)

save_figure(
  wrap_plots(signed, ncol = 2) +
    plot_annotation(tag_levels = "a"),
  "xtb_dft_signed_differences",
  width = 9,
  height = 8
)

save_figure(
  wrap_plots(absolute, ncol = 2) +
    plot_annotation(tag_levels = "a"),
  "xtb_dft_absolute_differences",
  width = 9,
  height = 8
)

cat("\n===== GLOBAL CORRELATIONS =====\n")

print(
  stats[
    stats$group_type == "All",
    c("descriptor", "pearson_r", "spearman_rho", "mae")
  ],
  row.names = FALSE
)

cat("\n===== DIPOLE BY CHARGE GROUP =====\n")

print(
  stats[
    stats$group_type == "Charge group" &
      stats$descriptor == "dipole_magnitude_D",
    c("group", "n", "pearson_r", "spearman_rho", "mae", "bias")
  ],
  row.names = FALSE
)

cat("\nXTB_DFT_FIGURES: PASS\n")
