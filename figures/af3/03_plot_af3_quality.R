library(ggplot2)
library(patchwork)
library(jsonlite)

stopifnot(
  requireNamespace("svglite", quietly = TRUE)
)

# ==================================================
# Configuration
# ==================================================

OUTPUT <- "figures/af3"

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
  file.path(DATA, "descriptive_summary.json")
)

extraction <- fromJSON(
  file.path(DATA, "summary.json")
)

stopifnot(
  summary$status == "PASS",
  summary$peptide_count == 8982,
  extraction$mode == "full",
  extraction$status == "PASS",
  sha256(file.path(DATA, "summary.json")) ==
    summary$extraction_summary_sha256
)

for (filename in names(extraction$output_sha256)) {

  stopifnot(
    sha256(file.path(DATA, filename)) ==
      extraction$output_sha256[[filename]]
  )
}

for (filename in names(summary$output_sha256)) {

  stopifnot(
    sha256(file.path(DATA, filename)) ==
      summary$output_sha256[[filename]]
  )
}

metrics <- read.csv(
  file.path(DATA, "af3_structural_assessment.csv"),
  na.strings = "",
  stringsAsFactors = FALSE
)

rama <- read.csv(
  file.path(DATA, "ramachandran_angles.csv")
)

pae <- read.csv(
  file.path(DATA, "representative_pae_corrected.csv")
)

stopifnot(
  nrow(metrics) == 8982,
  nrow(rama) == summary$ramachandran_pairs
)

metrics$structural_class <- factor(
  metrics$structural_class,
  levels = names(CLASS_COLORS)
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
      plot.margin = margin(7, 12, 7, 7)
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
    width,
    height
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
    units = "in",
    device = pdf_device,
    bg = "white"
  )

  ggsave(
    file.path(OUTPUT, paste0(filename, ".svg")),
    plot = plot,
    width = width,
    height = height,
    units = "in",
    device = svglite::svglite,
    bg = "white"
  )

  ggsave(
    file.path(OUTPUT, paste0(filename, ".png")),
    plot = plot,
    width = width,
    height = height,
    units = "in",
    dpi = 600,
    bg = "white"
  )

  cat("SAVED:", filename, "\n")
}

# ==================================================
# Panel A: Mean all-atom pLDDT
# ==================================================

p_plddt <- ggplot(
  metrics,
  aes(x = mean_atom_plddt)
) +

  geom_histogram(
    binwidth = 2.5,
    boundary = 0,
    fill = BLUE,
    colour = "white",
    linewidth = 0.15
  ) +

  geom_vline(
    xintercept = c(50, 70, 90),
    linetype = "dotted",
    colour = GREY,
    linewidth = 0.4
  ) +

  geom_vline(
    xintercept = median(metrics$mean_atom_plddt),
    colour = DARK,
    linetype = "dashed",
    linewidth = 0.5
  ) +

  scale_x_continuous(
    breaks = seq(0, 100, 20)
  ) +

  scale_y_continuous(labels = comma) +

  coord_cartesian(xlim = c(0, 100)) +

  labs(
    title = "pLDDT distribution",
    subtitle = paste0(
      "n = 8,982; median = ",
      sprintf("%.1f", median(metrics$mean_atom_plddt))
    ),
    x = "Mean all-atom pLDDT",
    y = "Number of peptides"
  )

# ==================================================
# Panel B: Structural classes
# ==================================================

p_class <- ggplot(
  metrics,
  aes(
    x = structural_class,
    y = mean_atom_plddt,
    fill = structural_class
  )
) +

  geom_violin(
    trim = TRUE,
    scale = "width",
    alpha = 0.65,
    colour = NA
  ) +

  geom_boxplot(
    width = 0.18,
    outlier.shape = NA,
    fill = "white",
    colour = DARK,
    linewidth = 0.35
  ) +

  scale_fill_manual(values = CLASS_COLORS) +

  scale_x_discrete(labels = CLASS_LABELS) +

  scale_y_continuous(
    breaks = seq(0, 100, 20)
  ) +

  coord_cartesian(ylim = c(0, 100)) +

  labs(
    title = "pLDDT by structural class",
    x = NULL,
    y = "Mean all-atom pLDDT"
  ) +

  theme(legend.position = "none")

# ==================================================
# Panel C: Sequence length dependence
# ==================================================

rho <- cor(
  metrics$sequence_length,
  metrics$mean_atom_plddt,
  method = "spearman"
)

p_length <- ggplot(
  metrics,
  aes(
    x = sequence_length,
    y = mean_atom_plddt
  )
) +

  geom_point(
    colour = BLUE,
    alpha = 0.18,
    size = 0.65
  ) +

  geom_smooth(
    method = "loess",
    formula = y ~ x,
    span = 0.75,
    se = FALSE,
    colour = DARK,
    linewidth = 0.8
  ) +

  coord_cartesian(ylim = c(0, 100)) +

  labs(
    title = "Sequence length dependence",
    subtitle = paste0(
      "Spearman rho = ",
      sprintf("%.3f", rho)
    ),
    x = "Sequence length (amino acids)",
    y = "Mean all-atom pLDDT"
  )

# ==================================================
# Panel D: Mean off-diagonal PAE
# ==================================================

pae_metrics <- metrics[
  is.finite(metrics$mean_pae_offdiagonal),
]

p_pae <- ggplot(
  pae_metrics,
  aes(x = mean_pae_offdiagonal)
) +

  geom_histogram(
    binwidth = 0.5,
    boundary = 0,
    fill = TEAL,
    colour = "white",
    linewidth = 0.15
  ) +

  geom_vline(
    xintercept = median(
      pae_metrics$mean_pae_offdiagonal
    ),
    colour = DARK,
    linetype = "dashed",
    linewidth = 0.5
  ) +

  scale_y_continuous(labels = comma) +

  labs(
    title = "PAE distribution",
    subtitle = paste0(
      "n = ", comma(nrow(pae_metrics)),
      "; median = ",
      sprintf("%.2f", median(
        pae_metrics$mean_pae_offdiagonal
      )),
      " \u00c5"
    ),
    x = "Mean off-diagonal PAE (\u00c5)",
    y = "Number of peptides"
  )

# ==================================================
# Standalone diagnostic: Representative PAE matrix
# ==================================================

L <- summary$representative_length

p_heatmap <- ggplot(
  pae,
  aes(
    x = evaluated_residue,
    y = aligned_residue,
    fill = pae
  )
) +

  geom_tile() +

  scale_fill_gradient(
    low = "#145A32",
    high = "#F7FCF5",
    limits = c(0, max(31.75, pae$pae)),
    name = "PAE (\u00c5)"
  ) +

  scale_x_continuous(
    breaks = unique(c(1, seq(5, L, 5), L)),
    expand = c(0, 0)
  ) +

  scale_y_reverse(
    breaks = unique(c(1, seq(5, L, 5), L)),
    expand = c(0, 0)
  ) +

  coord_fixed() +

  labs(
    title = "Representative PAE matrix",
    subtitle = paste0(
      summary$representative_peptide,
      " (", L, " aa)"
    ),
    x = "Evaluated residue",
    y = "Aligned residue"
  ) +

  theme(
    panel.grid = element_blank(),
    legend.position = "right"
  )

# ==================================================
# Panel E: Length dependence of AF3 metrics
# ==================================================

correlations <- read.csv(
  file.path(DATA, "af3_length_correlations.csv"),
  stringsAsFactors = FALSE
)

METRIC_LABELS <- c(
  "mean_atom_plddt" = "All-atom pLDDT",
  "mean_ca_plddt" = "C\u03b1-pLDDT",
  "mean_pae_offdiagonal" = "PAE",
  "ptm" = "pTM"
)

stopifnot(
  nrow(correlations) == 4,
  setequal(
    correlations$metric,
    names(METRIC_LABELS)
  ),
  all(is.finite(correlations$spearman_rho)),
  all(abs(correlations$spearman_rho) <= 1)
)

correlations$metric_label <- factor(
  unname(METRIC_LABELS[correlations$metric]),
  levels = rev(unname(METRIC_LABELS))
)

correlations$direction <- ifelse(
  correlations$spearman_rho < 0,
  "Negative",
  "Positive"
)

correlations$label <- sprintf(
  "%.3f",
  correlations$spearman_rho
)

correlations$label_x <-
  correlations$spearman_rho +
  ifelse(
    correlations$spearman_rho < 0,
    -0.035,
    0.035
  )

p_correlation <- ggplot(
  correlations,
  aes(
    x = spearman_rho,
    y = metric_label,
    fill = direction
  )
) +

  geom_col(
    width = 0.52
  ) +

  geom_vline(
    xintercept = 0,
    colour = DARK,
    linewidth = 0.5
  ) +

  geom_text(
    aes(
      x = label_x,
      label = label,
      hjust = ifelse(spearman_rho < 0, 1, 0)
    ),
    size = 3,
    colour = DARK
  ) +

  scale_fill_manual(
    values = c(
      "Negative" = BLUE,
      "Positive" = TEAL
    )
  ) +

  scale_x_continuous(
    breaks = c(-1, -0.5, 0, 0.5, 1)
  ) +

  coord_cartesian(
    xlim = c(-1, 1)
  ) +

  labs(
    title = "Length dependence of AF3 metrics",
    x = expression("Spearman " * rho),
    y = NULL
  ) +

  theme(
    legend.position = "none",
    axis.ticks.y = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.major.x = element_line(
      colour = "#E6E6E6",
      linewidth = 0.3,
      linetype = "dashed"
    )
  )

# ==================================================
# Panel F: Ramachandran density
# ==================================================

# Periodic two-dimensional Gaussian smoothing.
# Both backbone torsion angles are circular variables.

BIN_WIDTH <- 5
SIGMA <- 7.5

N_BINS <- as.integer(360 / BIN_WIDTH)

angle_bin <- function(x) {
  as.integer(
    floor(((x + 180) %% 360) / BIN_WIDTH)
  ) + 1L
}

phi_bin <- angle_bin(rama$phi)
psi_bin <- angle_bin(rama$psi)

counts <- matrix(
  tabulate(
    phi_bin + (psi_bin - 1L) * N_BINS,
    nbins = N_BINS^2
  ),
  nrow = N_BINS,
  ncol = N_BINS
)

stopifnot(sum(counts) == nrow(rama))

radius <- ceiling(3 * SIGMA / BIN_WIDTH)

offsets <- seq(-radius, radius)

weights <- exp(
  -0.5 * (offsets * BIN_WIDTH / SIGMA)^2
)

weights <- weights / sum(weights)

smooth_axis <- function(mat, axis) {

  result <- matrix(
    0,
    nrow = N_BINS,
    ncol = N_BINS
  )

  for (k in seq_along(offsets)) {

    idx <- (
      (seq_len(N_BINS) - 1L + offsets[k]) %% N_BINS
    ) + 1L

    shifted <- if (axis == 1) {
      mat[idx, , drop = FALSE]
    } else {
      mat[, idx, drop = FALSE]
    }

    result <- result + weights[k] * shifted
  }

  result
}

smoothed <- smooth_axis(
  smooth_axis(counts, 1),
  2
)

stopifnot(
  abs(sum(smoothed) - nrow(rama)) < 1e-6
)

centres <- seq(
  -180 + BIN_WIDTH / 2,
   180 - BIN_WIDTH / 2,
   by = BIN_WIDTH
)

rama_grid <- expand.grid(
  phi = centres,
  psi = centres
)

rama_grid$density <- as.vector(smoothed)

p_rama <- ggplot(
  rama_grid,
  aes(x = phi, y = psi)
) +

  geom_raster(
    aes(fill = density),
    interpolate = TRUE
  ) +

  scale_fill_gradientn(
    colours = c(
      "#FFFFFF",
      "#DCE8F5",
      "#2166AC",
      "#22B8CF",
      "#39B54A",
      "#FEE825",
      "#F46D43",
      "#E31A1C",
      "#A50026",
      "#A50026"
    ),
    values = sqrt(
      c(0, 5, 25, 100, 250, 500, 1000, 2500, 4000,
        max(4000.01, rama_grid$density))
    ) / sqrt(max(4000.01, rama_grid$density)),
    limits = c(0, max(4000.01, rama_grid$density)),
    breaks = c(0, 100, 500, 1000, 2500, 4000),
    labels = comma,
    trans = "sqrt",
    name = "Smoothed\nresidue count",
    guide = guide_colourbar(
      barheight = grid::unit(35, "mm"),
      barwidth = grid::unit(4, "mm")
    )
  ) +

  geom_hline(
    yintercept = 0,
    colour = GREY,
    linewidth = 0.25,
    linetype = "dashed"
  ) +

  geom_vline(
    xintercept = 0,
    colour = GREY,
    linewidth = 0.25,
    linetype = "dashed"
  ) +

  scale_x_continuous(
    breaks = c(-180, -90, 0, 90, 180)
  ) +

  scale_y_continuous(
    breaks = c(-180, -90, 0, 90, 180)
  ) +

  annotate(
    "label",
    x = -145,
    y = 100,
    label = "beta",
    parse = TRUE,
    size = 4.5,
    colour = DARK,
    fill = "white",
    alpha = 0.9,
    linewidth = 0.2,
    label.padding = grid::unit(0.12, "lines")
  ) +

  annotate(
    "label",
    x = -105,
    y = -75,
    label = "alpha",
    parse = TRUE,
    size = 4.5,
    colour = DARK,
    fill = "white",
    alpha = 0.9,
    linewidth = 0.2,
    label.padding = grid::unit(0.12, "lines")
  ) +

  annotate(
    "label",
    x = 105,
    y = 65,
    label = "alpha[L]",
    parse = TRUE,
    size = 4.5,
    colour = DARK,
    fill = "white",
    alpha = 0.9,
    linewidth = 0.2,
    label.padding = grid::unit(0.12, "lines")
  ) +

  coord_fixed(
    xlim = c(-180, 180),
    ylim = c(-180, 180),
    expand = FALSE
  ) +

  labs(
    title = "Ramachandran distribution",
    subtitle = paste0(
      "n = ", comma(nrow(rama)), " angle pairs"
    ),
    x = expression(phi~"(degrees)"),
    y = expression(psi~"(degrees)")
  ) +

  theme(
    panel.grid = element_blank(),
    legend.position = "right"
  )

# ==================================================
# Individual panels
# ==================================================

plots <- list(
  plddt_distribution = p_plddt,
  plddt_by_class = p_class,
  plddt_vs_length = p_length,
  pae_distribution = p_pae,
  representative_pae = p_heatmap,
  length_correlations = p_correlation,
  ramachandran_plot = p_rama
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

supplementary <- (
  (p_plddt | p_class) /
  (p_length | p_pae) /
  (p_correlation | p_rama)
) +

  plot_annotation(
    tag_levels = "a"
  )

save_figure(
  supplementary,
  "af3_supplementary_v1",
  width = 9,
  height = 11
)

cat("AF3_FIGURES: PASS\n")
