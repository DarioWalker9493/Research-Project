library(ggplot2)
library(patchwork)
library(jsonlite)

stopifnot(requireNamespace("svglite", quietly = TRUE))

OUTPUT <- "figures/xtb_vs_dft"
DATA <- file.path(OUTPUT, "data/atomic_comparison")

BLUE <- "#4477AA"
PURPLE <- "#AA3377"
DARK <- "#333333"
GREY <- "#999999"

METHOD_COLORS <- c(
  "Mulliken" = BLUE,
  "Löwdin" = PURPLE
)

CLASS_LEVELS <- c(
  "Unmodified",
  "Terminally modified",
  "Disulfide-containing"
)

comma <- function(x) {
  format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
}

# ==================================================
# Input integrity
# ==================================================

checksums <- strsplit(
  readLines(file.path(DATA, "SHA256SUMS")),
  "[[:space:]]+"
)

for (entry in checksums) {

  actual <- system2(
    "sha256sum",
    shQuote(file.path(DATA, entry[2])),
    stdout = TRUE
  )

  stopifnot(
    strsplit(actual[1], "[[:space:]]+")[[1]][1] == entry[1]
  )
}

summary <- fromJSON(file.path(DATA, "summary.json"))

stopifnot(
  summary$status == "PASS",
  summary$peptides == 8982,
  summary$matched_atoms == 3012016
)

read_data <- function(name) {
  read.csv(
    file.path(DATA, name),
    stringsAsFactors = FALSE
  )
}

charges <- read_data("atomic_charge_statistics.csv")
charge_density <- read_data("atomic_charge_density.csv")
peptides <- read_data("atomic_charge_per_peptide.csv")

bonds <- read_data("mayer_bond_statistics.csv")
bond_density <- read_data("mayer_bond_density.csv")
coverage <- read_data("mayer_bond_coverage.csv")

stopifnot(
  nrow(peptides) == 2 * 8982,
  all(charges$n[charges$element == "All"] == 3012016),
  sum(charge_density$count[
    charge_density$element == "All"
  ]) == 2 * 3012016,
  sum(bond_density$count[
    bond_density$element_pair == "All"
  ]) == bonds$n[bonds$element_pair == "All"],
  all(coverage$common + coverage$dft_only +
      coverage$xtb_only == coverage$union)
)

cat("ATOMIC_COMPARISON_INPUT_INTEGRITY: PASS\n")

# ==================================================
# Publication theme
# ==================================================

theme_set(
  theme_classic(base_size = 10, base_family = "sans") +
    theme(
      plot.title = element_text(
        size = 11, margin = margin(b = 5)
      ),
      plot.subtitle = element_text(
        size = 8, colour = DARK,
        margin = margin(b = 7)
      ),
      plot.tag = element_text(size = 14),
      axis.title = element_text(size = 9),
      axis.text = element_text(size = 8, colour = DARK),
      axis.line = element_line(linewidth = 0.35),
      axis.ticks = element_line(linewidth = 0.35),
      panel.grid.major.y = element_line(
        colour = "#E6E6E6", linewidth = 0.25
      ),
      legend.title = element_text(size = 8),
      legend.text = element_text(size = 7.5),
      plot.margin = margin(7, 7, 7, 7)
    )
)

save_figure <- function(plot, name, width = 5.5, height = 4.8) {

  pdf_device <- if (capabilities("cairo")) {
    grDevices::cairo_pdf
  } else {
    grDevices::pdf
  }

  ggsave(
    file.path(OUTPUT, paste0(name, ".pdf")),
    plot, width = width, height = height,
    device = pdf_device, bg = "white"
  )

  ggsave(
    file.path(OUTPUT, paste0(name, ".svg")),
    plot, width = width, height = height,
    device = svglite::svglite, bg = "white"
  )

  ggsave(
    file.path(OUTPUT, paste0(name, ".png")),
    plot, width = width, height = height,
    dpi = 600, bg = "white"
  )

  cat("SAVED:", name, "\n")
}

# ==================================================
# Shared parity plot function
# ==================================================

BIN_WIDTH <- summary$density_bin_width

count_scale <- function() {
  scale_fill_gradientn(
    colours = c(
      "#C8DFF0", "#76ACD3", "#377CB1",
      "#184E79", "#082D4D"
    ),
    trans = "log10",
    labels = comma,
    name = "Count"
  )
}

parity <- function(d, s, title, xlab, ylab, limits = NULL) {

  stopifnot(sum(d$count) == s$n)

  if (is.null(limits)) {

    limits <- range(c(d$dft_value, d$xtb_value)) +
      c(-BIN_WIDTH, BIN_WIDTH)
  }

  ggplot(
    d,
    aes(x = dft_value, y = xtb_value, fill = count)
  ) +
    geom_tile(
      width = BIN_WIDTH,
      height = BIN_WIDTH
    ) +
    geom_abline(
      slope = 1, intercept = 0,
      linetype = "dashed",
      colour = DARK,
      linewidth = 0.5
    ) +
    count_scale() +
    coord_fixed(
      xlim = limits,
      ylim = limits
    ) +
    labs(
      title = title,
      subtitle = sprintf(
        paste0(
          "Pearson r = %.4f | Spearman ρ = %.4f",
          "\nn = %s | MAE = %.3f"
        ),
        s$pearson_r,
        s$spearman_rho,
        comma(s$n),
        s$mae
      ),
      x = xlab,
      y = ylab
    ) +
    theme(panel.grid.major = element_blank())
}

# ==================================================
# A/B: Atomic charge parity
# ==================================================

charge_all <- subset(
  charge_density,
  element == "All"
)

charge_limits <- range(
  c(charge_all$dft_value, charge_all$xtb_value)
) + c(-BIN_WIDTH, BIN_WIDTH)

p_mulliken <- parity(
  subset(charge_all, scheme == "mulliken"),
  subset(charges, scheme == "mulliken" & element == "All"),
  "Mulliken atomic charges",
  "DFT partial charge (e)",
  "GFN2-xTB partial charge (e)",
  charge_limits
)

p_loewdin <- parity(
  subset(charge_all, scheme == "loewdin"),
  subset(charges, scheme == "loewdin" & element == "All"),
  "Löwdin atomic charges",
  "DFT partial charge (e)",
  "GFN2-xTB partial charge (e)",
  charge_limits
)

# ==================================================
# Heatmap function
# ==================================================

heatmap <- function(d, title, subtitle) {

  d$text_colour <- ifelse(
    !is.na(d$value) & abs(d$value) > 0.60,
    "white", DARK
  )

  d$label <- ifelse(
    is.na(d$value),
    "—",
    sprintf("%.2f", d$value)
  )

  j <- which(
    as.character(d$metric) == "Jaccard" &
    is.finite(d$value)
  )

  d$label[j] <- sprintf("%.3f", d$value[j])

  d$label[j[d$value[j] > 0 &
            d$value[j] < 0.001]] <- "<0.001"

  d$label[j[d$value[j] > 0.999 &
            d$value[j] < 1]] <- ">0.999"

  ggplot(d, aes(x = metric, y = row, fill = value)) +
    geom_tile(colour = "white", linewidth = 0.45) +
    geom_text(
      aes(label = label, colour = text_colour),
      size = 2.85
    ) +
    scale_colour_identity() +
    scale_fill_gradient2(
      low = PURPLE,
      mid = "#FAFAFA",
      high = BLUE,
      midpoint = 0,
      limits = c(-1, 1),
      breaks = c(-1, -0.5, 0, 0.5, 1),
      na.value = "#EEEEEE",
      name = "Value"
    ) +
    labs(
      title = title,
      subtitle = subtitle,
      x = NULL, y = NULL
    ) +
    theme(
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      panel.grid = element_blank(),
      axis.text.x = element_text(size = 8),
      axis.text.y = element_text(size = 7.5)
    )
}

# ==================================================
# C: Element-specific charge correlations
# ==================================================

element_order <- c("All", "C", "H", "N", "O", "S", "P")

charge_heat <- do.call(rbind, lapply(
  c("mulliken", "loewdin"),
  function(scheme) {

    a <- charges[charges$scheme == scheme, , drop = FALSE]

    method <- if (scheme == "mulliken") {
      "Mulliken"
    } else {
      "Löwdin"
    }

    rbind(
      data.frame(
        element = a$element,
        n = a$n,
        metric = paste0(method, "\nr"),
        value = a$pearson_r
      ),
      data.frame(
        element = a$element,
        n = a$n,
        metric = paste0(method, "\nρ"),
        value = a$spearman_rho
      )
    )
  }
))

stopifnot(
  nrow(charge_heat) == 28,
  !anyDuplicated(charge_heat[c("element", "metric")])
)

charge_heat$value[charge_heat$n < 30] <- NA_real_

charge_heat$row <- factor(
  charge_heat$element,
  levels = rev(element_order),
  labels = rev(c("All", "C", "H", "N", "O", "S", "P (n = 5)"))
)

charge_heat$metric <- factor(
  charge_heat$metric,
  levels = c(
    "Mulliken\nr", "Mulliken\nρ",
    "Löwdin\nr", "Löwdin\nρ"
  )
)

p_charge_corr <- heatmap(
  charge_heat,
  "Atomic charge correlations by element",
  "Pearson r and Spearman ρ; grey indicates n < 30"
)

# ==================================================
# D: Per-peptide correlations
# ==================================================

peptides$method <- factor(
  ifelse(
    peptides$scheme == "mulliken",
    "Mulliken", "Löwdin"
  ),
  levels = names(METHOD_COLORS)
)

peptides$structural_class <- factor(
  peptides$structural_class,
  levels = CLASS_LEVELS
)

stopifnot(!anyNA(peptides$structural_class))

valid_peptides <- peptides[
  is.finite(peptides$spearman_rho),
]

cat("\n===== VALID PER-PEPTIDE CORRELATIONS =====\n")
print(table(valid_peptides$method))

cat("\n===== UNDEFINED PER-PEPTIDE CORRELATIONS =====\n")
print(table(
  peptides$method,
  is.finite(peptides$spearman_rho)
))

p_peptide <- ggplot(
  valid_peptides,
  aes(
    x = structural_class,
    y = spearman_rho,
    fill = method,
    group = interaction(structural_class, method)
  )
) +
  geom_hline(
    yintercept = 0,
    colour = GREY,
    linewidth = 0.35
  ) +
  geom_violin(
    position = position_dodge(width = 0.82),
    width = 0.8,
    scale = "width",
    trim = TRUE,
    alpha = 0.65,
    colour = DARK,
    linewidth = 0.3
  ) +
  geom_boxplot(
    position = position_dodge(width = 0.82),
    width = 0.13,
    fill = "white",
    colour = DARK,
    outlier.shape = NA,
    linewidth = 0.3
  ) +
  scale_fill_manual(values = METHOD_COLORS) +
  scale_x_discrete(
    labels = c(
      "Unmodified",
      "Terminally\nmodified",
      "Disulfide-\ncontaining"
    )
  ) +
  scale_y_continuous(
    breaks = scales::breaks_pretty(n = 5)
  ) +
  coord_cartesian(
    ylim = c(
      max(-1, min(
        0.7,
        floor(
          (min(valid_peptides$spearman_rho) - 0.02) * 10
        ) / 10
      )),
      1
    )
  ) +
  labs(
    title = "Per-peptide charge correlations",
    subtitle = "Finite correlations; boxes indicate median and IQR",
    x = NULL,
    y = "Spearman ρ",
    fill = NULL
  ) +
  theme(legend.position = "top")

# ==================================================
# E: Mayer bond-order parity
# ==================================================

p_bond <- parity(
  subset(bond_density, element_pair == "All"),
  subset(bonds, element_pair == "All"),
  "Mayer bond orders",
  "DFT Mayer bond order",
  "GFN2-xTB Mayer bond order"
)

# ==================================================
# F: Bond correlations and printed-pair overlap
# ==================================================

bond <- merge(
  bonds,
  coverage,
  by = "element_pair",
  sort = FALSE
)

stopifnot(all(bond$n == bond$common))

bond$pearson_r[bond$n < 30] <- NA_real_
bond$spearman_rho[bond$n < 30] <- NA_real_

pair_levels <- bonds$element_pair

bond$row_label <- paste0(
  bond$element_pair,
  " (", comma(bond$n), ")"
)

bond_heat <- rbind(
  data.frame(
    row = bond$row_label,
    metric = "Pearson r",
    value = bond$pearson_r
  ),
  data.frame(
    row = bond$row_label,
    metric = "Spearman ρ",
    value = bond$spearman_rho
  ),
  data.frame(
    row = bond$row_label,
    metric = "Jaccard",
    value = bond$jaccard
  )
)

bond_heat$row <- factor(
  bond_heat$row,
  levels = rev(bond$row_label[
    match(pair_levels, bond$element_pair)
  ])
)

bond_heat$metric <- factor(
  bond_heat$metric,
  levels = c("Pearson r", "Spearman ρ", "Jaccard")
)

p_bond_corr <- heatmap(
  bond_heat,
  "Mayer correlations and coverage",
  paste0(
    "Common printed pairs (n); ",
    "correlations omitted for n < 30"
  )
)

# ==================================================
# Export individual panels
# ==================================================

save_figure(p_mulliken, "mulliken_atomic_comparison")
save_figure(p_loewdin, "loewdin_atomic_comparison")
save_figure(p_charge_corr, "atomic_correlations_by_element")
save_figure(p_peptide, "atomic_correlations_by_peptide")
save_figure(p_bond, "mayer_bond_comparison")

save_figure(
  p_bond_corr,
  "mayer_correlations_by_element_pair",
  width = 5.5,
  height = 6
)

# ==================================================
# Combined supplementary figure
# ==================================================

combined <-
  (p_mulliken | p_loewdin) /
  (p_charge_corr | p_peptide) /
  (p_bond | p_bond_corr) +
  plot_layout(heights = c(1, 1, 1.30)) +
  plot_annotation(
    tag_levels = "a",
    caption = paste0(
      "n = 8,982 matched peptides. ",
      "Dashed line: identity. ",
      "Mayer print threshold: |BO| = 0.1."
    ),
    theme = theme(
      plot.caption = element_text(size = 8)
    )
  )

save_figure(
  combined,
  "xtb_dft_atomic_supplementary_v1",
  width = 11.5,
  height = 15.2
)

cat("\n===== MEDIAN PER-PEPTIDE CORRELATIONS =====\n")

print(aggregate(
  spearman_rho ~ method + structural_class,
  data = valid_peptides,
  FUN = median
))

cat("\nXTB_DFT_ATOMIC_FIGURES: PASS\n")
