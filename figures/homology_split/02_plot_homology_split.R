library(ggplot2)
library(patchwork)
library(jsonlite)

stopifnot(requireNamespace("svglite", quietly = TRUE))

STATS <- paste0(
  "artifacts/homology_split/v1/",
  "partition_identity60/descriptive_statistics"
)

OUTPUT <- "figures/homology_split"

SUMMARY <- fromJSON(file.path(STATS, "summary.json"))

stopifnot(SUMMARY$status == "PASS")

# ==================================================
# Publication style
# ==================================================

BLUE   <- "#4477AA"
TEAL   <- "#228833"
GOLD   <- "#CCBB44"
PURPLE <- "#AA3377"
GREY   <- "#999999"
DARK   <- "#333333"

SPLITS <- c("train", "val", "test")

SPLIT_LABELS <- c(
  train = "Training",
  val = "Validation",
  test = "Test"
)

SPLIT_COLORS <- c(
  train = BLUE,
  val = GOLD,
  test = TEAL
)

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
        colour = DARK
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
      legend.position = "bottom",
      legend.title = element_blank(),
      legend.text = element_text(size = 8),
      plot.margin = margin(7, 12, 7, 7)
    )
}

theme_set(theme_publication())

sha256 <- function(path) {
  result <- system2(
    "sha256sum", shQuote(path), stdout = TRUE
  )
  hash <- strsplit(result[1], "\\s+")[[1]][1]
  stopifnot(grepl("^[a-f0-9]{64}$", hash))
  hash
}

load_table <- function(filename) {

  path <- file.path(STATS, filename)

  stopifnot(
    sha256(path) == SUMMARY$output_sha256[[filename]]
  )

  df <- read.csv(
    path,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  if ("split" %in% names(df)) {
    df$split <- factor(df$split, levels = SPLITS)
  }

  df
}

comma <- function(x) {
  format(
    x,
    big.mark = ",",
    scientific = FALSE,
    trim = TRUE
  )
}

split_fill <- function() {
  scale_fill_manual(
    values = SPLIT_COLORS,
    labels = SPLIT_LABELS
  )
}

split_color <- function() {
  scale_color_manual(
    values = SPLIT_COLORS,
    labels = SPLIT_LABELS
  )
}

saved_files <- character()

save_figure <- function(plot, filename, width, height) {

  pdf_device <- if (capabilities("cairo")) {
    grDevices::cairo_pdf
  } else {
    grDevices::pdf
  }

  for (ext in c("pdf", "svg", "png")) {

    path <- file.path(
      OUTPUT, paste0(filename, ".", ext)
    )

    device <- switch(
      ext,
      pdf = pdf_device,
      svg = svglite::svglite,
      png = "png"
    )

    ggsave(
      filename = path,
      plot = plot,
      width = width,
      height = height,
      units = "in",
      device = device,
      dpi = 600,
      bg = "white"
    )

    saved_files <<- c(saved_files, path)
  }

  cat("SAVED:", filename, "\n")
}

# ==================================================
# MAIN FIGURE
# A. Threshold sensitivity
# ==================================================

thresholds <- load_table("threshold_comparison.csv")

p_threshold <- ggplot(
  thresholds,
  aes(
    x = identity_threshold_pct,
    y = largest_cluster_pct
  )
) +
  geom_vline(
    xintercept = 60,
    colour = PURPLE,
    linetype = "dashed",
    linewidth = 0.5
  ) +
  geom_line(colour = BLUE, linewidth = 0.75) +
  geom_point(colour = BLUE, size = 2.5) +
  geom_point(
    data = thresholds[
      thresholds$identity_threshold_pct == 60,
    ],
    colour = PURPLE,
    size = 3.5
  ) +
  geom_text(
    aes(label = sprintf("%.1f%%", largest_cluster_pct)),
    vjust = -1.4,
    size = 2.8
  ) +
  scale_x_continuous(
    breaks = c(50, 60, 70, 80),
    expand = expansion(mult = c(0.12, 0.12))
  ) +
  scale_y_continuous(
    limits = c(0, 100),
    expand = expansion(mult = c(0, 0.03))
  ) +
  labs(
    title = "Homology threshold sensitivity",
    x = "Global sequence identity threshold (%)",
    y = "Largest cluster (% of peptides)"
  )

# ==================================================
# B. Dataset allocation
# ==================================================

partition <- load_table("partition_summary.csv")

allocation <- rbind(
  data.frame(
    split = partition$split,
    population = "Peptides",
    percentage = partition$peptide_pct
  ),
  data.frame(
    split = partition$split,
    population = "MIC observations",
    percentage = partition$mic_pct
  )
)

allocation$population <- factor(
  allocation$population,
  levels = c("MIC observations", "Peptides")
)

allocation <- allocation[
  order(allocation$population, allocation$split),
]

allocation$label_position <- ave(
  allocation$percentage,
  allocation$population,
  FUN = function(x) cumsum(x) - x / 2
)

p_partition <- ggplot(
  allocation,
  aes(
    x = population,
    y = percentage,
    fill = split
  )
) +
  geom_col(
    width = 0.6,
    position = position_stack(reverse = TRUE)
  ) +
  geom_text(
    data = allocation,
    aes(
      x = as.numeric(population) + 0.36,
      y = label_position,
      label = sprintf("%.0f%%", percentage)
    ),
    inherit.aes = FALSE,
    vjust = 0,
    size = 2.5,
    colour = DARK
  ) +
  coord_flip() +
  split_fill() +
  scale_y_continuous(
    breaks = seq(0, 100, 20),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    title = "Dataset partitioning",
    x = NULL,
    y = "Population (%)"
  ) +
  theme(panel.grid.major.y = element_blank())

# ==================================================
# C. Cross-partition identity audit
# ==================================================

audit <- load_table("cross_partition_identity.csv")

audit$comparison <- factor(
  c(
    "Train - validation",
    "Train - test",
    "Validation - test"
  ),
  levels = rev(c(
    "Train - validation",
    "Train - test",
    "Validation - test"
  ))
)

p_audit <- ggplot(
  audit,
  aes(
    x = max_global_identity_pct,
    y = comparison
  )
) +
  geom_col(fill = TEAL, width = 0.6) +
  geom_vline(
    xintercept = 60,
    colour = PURPLE,
    linetype = "dashed",
    linewidth = 0.7
  ) +
  geom_text(
    aes(label = sprintf("%.2f%%", max_global_identity_pct)),
    hjust = 1.2,
    colour = "white",
    size = 2.9
  ) +
  scale_x_continuous(
    breaks = seq(0, 60, 15),
    limits = c(0, 65),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    title = "Cross-partition identity audit",
    subtitle = "Zero threshold violations",
    x = "Maximum global sequence identity (%)",
    y = NULL
  ) +
  theme(panel.grid.major.y = element_blank())

# ==================================================
# D. Species coverage
# ==================================================

p_species <- ggplot(
  partition,
  aes(x = split, y = species, fill = split)
) +
  geom_col(width = 0.65) +
  geom_text(
    aes(label = species),
    vjust = -0.4,
    size = 3
  ) +
  split_fill() +
  scale_x_discrete(labels = SPLIT_LABELS) +
  scale_y_continuous(
    limits = c(0, 350),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    title = "Bacterial species coverage",
    subtitle = "All species represented in training",
    x = NULL,
    y = "Number of bacterial species"
  ) +
  theme(legend.position = "none")

p_main <- (
  (p_threshold | p_partition) /
  (p_audit | p_species)
) +
  plot_annotation(tag_levels = "A")

save_figure(
  p_main,
  "homology_split_overview_v1",
  width = 8.5,
  height = 6.2
)

# ==================================================
# SUPPLEMENTARY FIGURE
# A. Cluster sizes
# ==================================================

cluster_sizes <- load_table(
  "cluster_size_distribution.csv"
)

p_clusters <- ggplot(
  cluster_sizes,
  aes(x = cluster_size, y = cluster_count)
) +
  geom_point(colour = BLUE, size = 1.7) +
  scale_x_log10(labels = comma) +
  scale_y_log10(labels = comma) +
  labs(
    title = "Homology cluster sizes",
    subtitle = "1,540 clusters at 60% identity",
    x = "Peptides per cluster (log scale)",
    y = "Number of clusters (log scale)"
  )

# ==================================================
# B. Sequence length by partition
# ==================================================

lengths <- load_table(
  "sequence_length_by_split.csv"
)

p_length <- ggplot(
  lengths,
  aes(
    x = sequence_length,
    y = percentage,
    colour = split
  )
) +
  geom_line(linewidth = 0.7) +
  split_color() +
  labs(
    title = "Sequence length distribution",
    x = "Sequence length (amino acids)",
    y = "Peptides within partition (%)"
  )

# ==================================================
# C. MIC distribution by partition
# ==================================================

mic <- load_table(
  "mic_distribution_by_split.csv"
)

p_mic <- ggplot(
  mic,
  aes(
    x = bin_center,
    y = percentage,
    colour = split
  )
) +
  geom_line(linewidth = 0.75) +
  split_color() +
  labs(
    title = "MIC distribution",
    x = expression(
      log[10](MIC / (mu * g ~ mL^{-1}))
    ),
    y = "Observations within partition (%)"
  )

# ==================================================
# D. Structural classes
# ==================================================

structure <- load_table(
  "structural_classes_by_split.csv"
)

structure$structural_class <- factor(
  structure$structural_class,
  levels = c(
    "simple_backbone_unmodified",
    "simple_backbone_terminal_modified",
    "disulfide"
  ),
  labels = c(
    "Unmodified",
    "Terminally modified",
    "Disulfide-containing"
  )
)

p_structure <- ggplot(
  structure,
  aes(
    x = structural_class,
    y = percentage,
    fill = split
  )
) +
  geom_col(
    position = position_dodge(width = 0.8),
    width = 0.7
  ) +
  coord_flip() +
  split_fill() +
  labs(
    title = "Structural class balance",
    x = NULL,
    y = "Peptides within partition (%)"
  )

# ==================================================
# E. Most frequent bacterial species
# ==================================================

species <- load_table(
  "species_distribution_by_split.csv"
)

species_total <- aggregate(
  count ~ species,
  data = species,
  FUN = sum
)

species_total <- species_total[
  order(-species_total$count, species_total$species),
]

top10 <- head(species_total$species, 10)

species_top <- species[
  species$species %in% top10,
]

species_top$species <- factor(
  species_top$species,
  levels = rev(top10)
)

p_species_distribution <- ggplot(
  species_top,
  aes(
    x = percentage,
    y = species,
    fill = split
  )
) +
  geom_col(
    position = position_dodge(width = 0.8),
    width = 0.7
  ) +
  split_fill() +
  labs(
    title = "Most frequent bacterial species",
    x = "MIC observations within partition (%)",
    y = NULL
  ) +
  theme(
    axis.text.y = element_text(
      face = "italic",
      size = 7
    ),
    panel.grid.major.y = element_blank()
  )

# ==================================================
# F. Species overlap
# ==================================================

overlap <- load_table("species_overlap.csv")

overlap$category <- factor(
  overlap$category,
  levels = rev(overlap$category)
)

p_overlap <- ggplot(
  overlap,
  aes(x = count, y = category)
) +
  geom_col(fill = TEAL, width = 0.65) +
  geom_text(
    aes(label = count),
    hjust = -0.15,
    size = 2.8
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.2))
  ) +
  labs(
    title = "Species overlap between partitions",
    x = "Number of bacterial species",
    y = NULL
  ) +
  theme(panel.grid.major.y = element_blank())

p_supplementary <- (
  (p_clusters | p_length) /
  (p_mic | p_structure) /
  (p_species_distribution | p_overlap)
) +
  plot_layout(heights = c(1, 1, 1.5)) +
  plot_annotation(tag_levels = "A")

save_figure(
  p_supplementary,
  "homology_split_supplementary_v1",
  width = 9.5,
  height = 10.5
)

# ==================================================
# Standalone figures
# ==================================================

panels <- list(
  homology_threshold_sensitivity = p_threshold,
  homology_partition_balance = p_partition,
  homology_leakage_audit = p_audit,
  homology_species_coverage = p_species,
  homology_cluster_sizes = p_clusters,
  homology_sequence_length_balance = p_length,
  homology_mic_balance = p_mic,
  homology_structural_class_balance = p_structure,
  homology_species_distribution = p_species_distribution,
  homology_species_overlap = p_overlap
)

for (name in names(panels)) {

  height <- if (
    name == "homology_species_distribution"
  ) {
    5.5
  } else {
    4.0
  }

  save_figure(
    panels[[name]],
    name,
    width = 6.5,
    height = height
  )
}

# ==================================================
# Figure provenance
# ==================================================

stopifnot(
  length(saved_files) == 36,
  all(file.exists(saved_files)),
  all(file.info(saved_files)$size > 0)
)

checksums <- vapply(saved_files, sha256, "")

writeLines(
  paste(
    checksums,
    basename(saved_files),
    sep = "  "
  ),
  file.path(OUTPUT, "SHA256SUMS")
)

writeLines(
  capture.output(sessionInfo()),
  file.path(STATS, "R_plotting_session_info.txt")
)

cat("\nFigures:", length(saved_files), "\n")
cat("HOMOLOGY_FIGURE_GENERATION: PASS\n")
