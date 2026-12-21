library(ggplot2)
library(patchwork)
library(jsonlite)

stopifnot(
  requireNamespace("svglite", quietly = TRUE)
)

# ==================================================
# Configuration
# ==================================================

OUTPUT <- "figures/dft"
DATA <- file.path(OUTPUT, "data")

BLUE   <- "#4477AA"
TEAL   <- "#228833"
GOLD   <- "#CCBB44"
PURPLE <- "#AA3377"
GREY   <- "#999999"
DARK   <- "#333333"

CLASS_COLORS <- c(
  "Unmodified" = BLUE,
  "Terminally modified" = TEAL,
  "Disulfide-containing" = GOLD
)

CLASS_LABELS <- c(
  "Unmodified" = "Unmodified",
  "Terminally modified" = "Terminally\nmodified",
  "Disulfide-containing" = "Disulfide-\ncontaining"
)

METHOD_COLORS <- c(
  "Mulliken" = BLUE,
  "Löwdin" = PURPLE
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

summary <- fromJSON(
  file.path(DATA, "summary.json")
)

stopifnot(
  summary$status == "PASS",
  summary$peptide_count == 8982,
  summary$atom_count == 3012016
)

for (filename in names(summary$output_sha256)) {

  stopifnot(
    sha256(file.path(DATA, filename)) ==
      summary$output_sha256[[filename]]
  )
}

stopifnot(
  "dft_frontier_spectrum_by_class.csv" %in%
    names(summary$output_sha256)
)

read_data <- function(filename) {

  read.csv(
    file.path(DATA, filename),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

df <- read_data("dft_properties.csv")

spectrum <- read_data(
  "dft_frontier_spectrum_by_class.csv"
)

charges <- read_data(
  "dft_atomic_charge_frequencies.csv"
)

charge_stats <- read_data(
  "dft_atomic_charge_statistics.csv"
)

corr <- read.csv(
  file.path(DATA, "dft_spearman_correlations.csv"),
  row.names = 1,
  check.names = FALSE
)

stopifnot(
  nrow(df) == 8982,
  nrow(spectrum) == 66,
  sum(charges$count) == 2 * 3012016,
  !anyDuplicated(df$peptide_id),
  all(df$dipole_magnitude_D > 0)
)

df$structural_class <- factor(
  df$structural_class,
  levels = names(CLASS_COLORS)
)

spectrum$structural_class <- factor(
  spectrum$structural_class,
  levels = names(CLASS_COLORS)
)

stopifnot(
  !anyNA(df$structural_class),
  !anyNA(spectrum$structural_class)
)

cat("DFT_INPUT_INTEGRITY: PASS\n")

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
        size = 13,
        margin = margin(r = 3)
      ),
      axis.title = element_text(size = 9),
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
      legend.title = element_text(size = 8),
      legend.text = element_text(size = 7),
      legend.key.height = grid::unit(3.5, "mm"),
      legend.key.width = grid::unit(5, "mm"),
      plot.margin = margin(5, 7, 5, 5)
    )
}

theme_set(theme_publication())

comma <- function(x) {

  format(
    x,
    big.mark = ",",
    scientific = FALSE,
    trim = TRUE
  )
}

# ==================================================
# Export function
# ==================================================

save_figure <- function(
    plot,
    filename,
    width = 4.5,
    height = 3.8
) {

  pdf_device <- if (capabilities("cairo")) {
    grDevices::cairo_pdf
  } else {
    grDevices::pdf
  }

  ggsave(
    file.path(OUTPUT, paste0(filename, ".pdf")),
    plot = plot,
    width = width,
    height = height,
    device = pdf_device,
    bg = "white"
  )

  ggsave(
    file.path(OUTPUT, paste0(filename, ".svg")),
    plot = plot,
    width = width,
    height = height,
    device = svglite::svglite,
    bg = "white"
  )

  ggsave(
    file.path(OUTPUT, paste0(filename, ".png")),
    plot = plot,
    width = width,
    height = height,
    dpi = 600,
    bg = "white"
  )

  cat("SAVED:", filename, "\n")
}

# ==================================================
# Panel A: HOMO and LUMO energy distributions
# ==================================================

energies <- rbind(
  data.frame(
    energy = df$homo_eV,
    orbital = "HOMO"
  ),
  data.frame(
    energy = df$lumo_eV,
    orbital = "LUMO"
  )
)

orbital_colors <- c(
  "HOMO" = BLUE,
  "LUMO" = PURPLE
)

energy_labels <- data.frame(
  orbital = c("HOMO", "LUMO"),
  x = c(
    median(df$homo_eV),
    median(df$lumo_eV)
  )
)

p_energy <- ggplot(
  energies,
  aes(
    x = energy,
    colour = orbital,
    fill = orbital
  )
) +

  geom_density(
    alpha = 0.30,
    linewidth = 0.7,
    adjust = 1.1
  ) +

  geom_vline(
    data = energy_labels,
    aes(xintercept = x, colour = orbital),
    linetype = "dashed",
    linewidth = 0.45,
    show.legend = FALSE
  ) +

  geom_label(
    data = energy_labels,
    aes(
      x = x,
      y = Inf,
      label = orbital,
      colour = orbital
    ),
    inherit.aes = FALSE,
    fill = "white",
    label.size = 0,
    fontface = "bold",
    size = 3.2,
    vjust = 1.15,
    show.legend = FALSE
  ) +

  scale_colour_manual(values = orbital_colors) +

  scale_fill_manual(values = orbital_colors) +

  scale_x_continuous(
    breaks = seq(-7, 0, 1),
    expand = expansion(mult = c(0.02, 0.02))
  ) +

  scale_y_continuous(
    expand = expansion(mult = c(0, 0.23))
  ) +

  labs(
    title = "Frontier orbital energy distributions",
    subtitle = "n = 8,982 peptides; dashed lines indicate medians",
    x = "Orbital energy (eV)",
    y = "Density",
    colour = NULL,
    fill = NULL
  ) +

  theme(
    legend.position = "none",
    legend.margin = margin(0, 0, 0, 0)
  )

# ==================================================
# Panel B: Gap by structural class
# ==================================================

class_n <- table(df$structural_class)

class_axis <- paste0(
  CLASS_LABELS,
  "\n(n = ",
  comma(as.numeric(class_n)),
  ")"
)

names(class_axis) <- names(CLASS_COLORS)

p_gap <- ggplot(
  df,
  aes(
    x = structural_class,
    y = homo_lumo_gap_eV,
    fill = structural_class
  )
) +

  geom_violin(
    trim = TRUE,
    scale = "width",
    width = 0.85,
    alpha = 0.65,
    colour = DARK,
    linewidth = 0.3
  ) +

  geom_boxplot(
    width = 0.15,
    fill = "white",
    colour = DARK,
    linewidth = 0.35,
    outlier.shape = NA
  ) +

  scale_fill_manual(values = CLASS_COLORS) +

  scale_x_discrete(labels = class_axis) +

  scale_y_continuous(
    breaks = seq(2, 6, 0.5)
  ) +

  labs(
    title = "HOMO–LUMO gap by structural class",
    subtitle = "Boxes indicate the median and interquartile range",
    x = NULL,
    y = "HOMO–LUMO gap (eV)"
  ) +

  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 7.5)
  )

# ==================================================
# Panel C: Frontier orbital spectrum
# ==================================================

spectrum$orbital_type <- factor(
  spectrum$orbital_type,
  levels = c("Occupied", "Unoccupied")
)

spectrum$offset <- ifelse(
  spectrum$orbital_type == "Occupied",
  spectrum$relative_index,
  spectrum$relative_index - 1
)

spectrum$display_index <- ifelse(
  spectrum$orbital_type == "Occupied",
  spectrum$offset,
  spectrum$offset + 20
)

p_spectrum <- ggplot(
  spectrum,
  aes(
    x = display_index,
    y = median,
    colour = structural_class,
    fill = structural_class,
    group = structural_class
  )
) +

  geom_ribbon(
    aes(
      ymin = q25,
      ymax = q75
    ),
    alpha = 0.15,
    colour = NA,
    show.legend = FALSE
  ) +

  geom_line(
    linewidth = 0.65
  ) +

  geom_point(
    size = 1.15
  ) +

  facet_wrap(
    ~orbital_type,
    scales = "free",
    nrow = 1
  ) +

  scale_colour_manual(
    values = CLASS_COLORS,
    labels = c(
      "Unmodified",
      "Terminally modified",
      "Disulfide-containing"
    )
  ) +

  scale_fill_manual(
    values = CLASS_COLORS
  ) +

  scale_x_continuous(
    breaks = c(-10, -5, 0, 20, 25, 30),
    labels = c(
      "-10", "-5", "HOMO",
      "LUMO", "+5", "+10"
    ),
    expand = expansion(mult = c(0.10, 0.10))
  ) +

  labs(
    title = "Frontier orbital energy spectrum",
    subtitle = "Median and interquartile range by structural class",
    x = "Relative orbital index",
    y = "Orbital energy (eV)",
    colour = NULL,
    fill = NULL
  ) +

  theme(
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold",
      size = 8
    ),
    panel.spacing = grid::unit(5, "mm"),
    axis.text.x = element_text(size = 7.5),
    legend.position = "bottom",
    legend.text = element_text(size = 6.5),
    legend.spacing.x = grid::unit(1, "mm"),
    legend.margin = margin(0, 0, 0, 0)
  )

# ==================================================
# Panel D: Dipole moment vs. sequence length
# ==================================================

rho_dipole <- cor(
  df$sequence_length,
  df$dipole_magnitude_D,
  method = "spearman"
)

p_dipole <- ggplot(
  df,
  aes(
    x = sequence_length,
    y = dipole_magnitude_D
  )
) +

  geom_bin_2d(
    bins = 75
  ) +

  scale_fill_gradientn(
    colours = c(
      "#C8DFF0",
      "#76ACD3",
      "#377CB1",
      "#184E79",
      "#082D4D"
    ),
    trans = "log10",
    name = "Count"
  ) +

  scale_x_continuous(
    breaks = seq(0, 140, 20)
  ) +

  scale_y_log10(
    breaks = c(
      5, 10, 20, 50, 100,
      200, 500, 1000, 2000
    ),
    labels = comma
  ) +

  labs(
    title = "Dipole moment vs. sequence length",
    subtitle = sprintf(
      "n = 8,982 peptides; Spearman ρ = %.3f",
      rho_dipole
    ),
    x = "Sequence length (amino acids)",
    y = "Dipole moment (D, log scale)"
  ) +

  theme(
    panel.grid = element_blank(),
    legend.position = "right"
  )

# ==================================================
# Panel E: Atomic partial charges
# ==================================================

elements <- c("C", "H", "N", "O", "S", "P")

charges$method <- ifelse(
  charges$method == "mulliken",
  "Mulliken",
  "Löwdin"
)

charge_stats$method <- ifelse(
  charge_stats$method == "mulliken",
  "Mulliken",
  "Löwdin"
)

charges$x <- match(
  charges$element,
  elements
) + ifelse(
  charges$method == "Mulliken",
  -0.18,
  0.18
)

charge_stats$x <- match(
  charge_stats$element,
  elements
) + ifelse(
  charge_stats$method == "Mulliken",
  -0.18,
  0.18
)

stopifnot(
  !anyNA(charges$x),
  !anyNA(charge_stats$x)
)

# Weighted densities from all charge observations.
# A common bandwidth is used for both methods.

violin_data <- list()

for (el in elements[elements != "P"]) {

  for (method_i in names(METHOD_COLORS)) {

    z <- charges[
      charges$element == el &
      charges$method == method_i,
    ]

    stopifnot(nrow(z) > 0)

    dens <- density(
      z$charge_e,
      weights = z$count / sum(z$count),
      bw = 0.015,
      from = min(z$charge_e),
      to = max(z$charge_e),
      n = 512
    )

    width <- 0.155 * dens$y / max(dens$y)

    center <- unique(z$x)

    violin_data[[paste(el, method_i)]] <- data.frame(
      x = c(
        center - width,
        rev(center + width)
      ),
      y = c(
        dens$x,
        rev(dens$x)
      ),
      group = paste(el, method_i),
      method = method_i
    )
  }
}

violins <- do.call(rbind, violin_data)

p_points <- charges[charges$element == "P", ]

p_points <- p_points[
  rep(seq_len(nrow(p_points)), p_points$count),
]

set.seed(42)

p_points$x <- p_points$x +
  runif(nrow(p_points), -0.05, 0.05)

p_charges <- ggplot() +

  geom_hline(
    yintercept = 0,
    colour = GREY,
    linewidth = 0.35,
    linetype = "dashed"
  ) +

  geom_polygon(
    data = violins,
    aes(
      x = x,
      y = y,
      group = group,
      fill = method,
      colour = method
    ),
    alpha = 0.60,
    linewidth = 0.3
  ) +

  geom_point(
    data = charge_stats[
      charge_stats$element != "P",
    ],
    aes(
      x = x,
      y = median
    ),
    shape = 21,
    size = 1.3,
    stroke = 0.3,
    colour = DARK,
    fill = "white"
  ) +

  geom_point(
    data = p_points,
    aes(
      x = x,
      y = charge_e,
      colour = method
    ),
    size = 1.3,
    show.legend = FALSE
  ) +

  scale_fill_manual(
    values = METHOD_COLORS,
    breaks = names(METHOD_COLORS)
  ) +

  scale_colour_manual(
    values = METHOD_COLORS,
    breaks = names(METHOD_COLORS)
  ) +

  scale_x_continuous(
    breaks = seq_along(elements),
    labels = c(
      "C", "H", "N", "O", "S", "P\n(n = 5)"
    ),
    limits = c(0.5, 6.5)
  ) +

  scale_y_continuous(
    breaks = seq(-1.25, 1, 0.25)
  ) +

  labs(
    title = "Atomic partial charge distributions",
    subtitle = "n = 3,012,016 atoms; white points indicate medians",
    x = "Element",
    y = "Partial charge (e)",
    fill = NULL,
    colour = NULL
  ) +

  theme(
    legend.position = "top",
    legend.margin = margin(0, 0, 0, 0)
  )

# ==================================================
# Panel F: Spearman correlation heatmap
# ==================================================

descriptor_names <- c(
  "sequence_length",
  "charge",
  "homo_eV",
  "lumo_eV",
  "homo_lumo_gap_eV",
  "dipole_magnitude_D",
  "mulliken_std",
  "loewdin_std"
)

descriptor_labels <- c(
  "Length",
  "Charge",
  "HOMO",
  "LUMO",
  "Gap",
  "Dipole",
  "Mulliken SD",
  "Löwdin SD"
)

mat <- as.matrix(
  corr[descriptor_names, descriptor_names]
)

stopifnot(
  all(is.finite(mat)),
  isTRUE(isSymmetric(mat)),
  all(abs(diag(mat) - 1) < 1e-8)
)

heat <- expand.grid(
  row = seq_len(nrow(mat)),
  col = seq_len(ncol(mat))
)

heat$rho <- as.vector(mat)

heat$label <- sprintf("%.2f", heat$rho)

heat$label[heat$label == "-0.00"] <- "0.00"

heat$text_colour <- ifelse(
  abs(heat$rho) > 0.60,
  "white",
  DARK
)

p_corr <- ggplot(
  heat,
  aes(
    x = col,
    y = row,
    fill = rho
  )
) +

  geom_tile(
    colour = "white",
    linewidth = 0.45
  ) +

  geom_text(
    aes(
      label = label,
      colour = text_colour
    ),
    size = 2.45
  ) +

  scale_colour_identity() +

  scale_fill_gradient2(
    low = "#AA3377",
    mid = "#FAFAFA",
    high = "#4477AA",
    midpoint = 0,
    limits = c(-1, 1),
    breaks = c(-1, -0.5, 0, 0.5, 1),
    name = "ρ"
  ) +

  scale_x_continuous(
    breaks = seq_along(descriptor_labels),
    labels = descriptor_labels,
    expand = c(0, 0)
  ) +

  scale_y_reverse(
    breaks = seq_along(descriptor_labels),
    labels = descriptor_labels,
    expand = c(0, 0)
  ) +

  coord_cartesian(expand = FALSE) +

  labs(
    title = "Electronic descriptor correlations",
    subtitle = "Spearman rank correlation coefficients",
    x = NULL,
    y = NULL
  ) +

  theme(
    panel.grid = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 7.5
    ),
    axis.text.y = element_text(size = 7.5),
    legend.position = "right",
    legend.key.width = grid::unit(3, "mm")
  )

# ==================================================
# Individual figures
# ==================================================

plots <- list(
  frontier_energy_distributions = p_energy,
  homo_lumo_gap_by_class = p_gap,
  frontier_orbital_spectrum = p_spectrum,
  dipole_vs_length = p_dipole,
  atomic_partial_charges = p_charges,
  descriptor_correlations = p_corr
)

for (filename in names(plots)) {

  save_figure(
    plots[[filename]],
    filename,
    width = 4.5,
    height = 3.8
  )
}

# ==================================================
# Combined supplementary figure
# ==================================================

supplementary <- wrap_plots(
  p_energy,
  p_gap,
  p_spectrum,
  p_dipole,
  p_charges,
  p_corr,
  ncol = 2,
  nrow = 3,
  byrow = TRUE,
  widths = c(1, 1),
  heights = c(1, 1, 1)
) +

  plot_annotation(
    tag_levels = "a"
  )

save_figure(
  supplementary,
  "dft_supplementary_v1",
  width = 9,
  height = 10.5
)

cat("DFT_FIGURES: PASS\n")
