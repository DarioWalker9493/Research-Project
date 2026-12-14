library(jsonlite)

# ==================================================
# Configuration
# ==================================================

DATA <- "figures/af3/data"

MASTER <- paste0(
  "artifacts/homology_split/v1/",
  "master_population.csv"
)

EXPECTED <- 8982L

CLASS_LEVELS <- c(
  "Unmodified",
  "Terminally modified",
  "Disulfide-containing"
)

EXPECTED_CLASSES <- c(
  3427L,
  4567L,
  988L
)

# ==================================================
# Helper functions
# ==================================================

sha256 <- function(path) {

  stopifnot(file.exists(path))

  result <- system2(
    "sha256sum",
    shQuote(path),
    stdout = TRUE
  )

  hash <- strsplit(result[1], "\\s+")[[1]][1]

  stopifnot(grepl("^[a-f0-9]{64}$", hash))

  hash
}

read_table <- function(path) {

  read.csv(
    path,
    stringsAsFactors = FALSE,
    na.strings = "",
    check.names = FALSE
  )
}

save_table <- function(df, filename) {

  write.csv(
    df,
    file.path(DATA, filename),
    row.names = FALSE,
    na = ""
  )
}

describe <- function(x, metric, group) {

  total <- length(x)

  x <- x[is.finite(x)]

  stopifnot(length(x) > 0)

  data.frame(
    metric = metric,
    group = group,
    n = length(x),
    missing = total - length(x),
    mean = mean(x),
    sd = sd(x),
    min = min(x),
    q1 = unname(quantile(x, 0.25)),
    median = median(x),
    q3 = unname(quantile(x, 0.75)),
    max = max(x)
  )
}

# ==================================================
# Extraction integrity
# ==================================================

summary <- fromJSON(
  file.path(DATA, "summary.json")
)

stopifnot(
  summary$status == "PASS",
  summary$mode == "full",
  summary$master_population == EXPECTED,
  summary$assessed_peptides == EXPECTED,
  sha256(MASTER) == summary$master_sha256
)

for (filename in names(summary$output_sha256)) {

  stopifnot(
    sha256(file.path(DATA, filename)) ==
      summary$output_sha256[[filename]]
  )
}

master <- read_table(MASTER)

metrics <- read_table(
  file.path(DATA, "af3_structural_assessment.csv")
)

rama <- read_table(
  file.path(DATA, "ramachandran_angles.csv")
)

pae <- read_table(
  file.path(DATA, "representative_pae.csv")
)

stopifnot(
  nrow(master) == EXPECTED,
  nrow(metrics) == EXPECTED,
  !anyDuplicated(master$dbaasp_id),
  !anyDuplicated(metrics$dbaasp_id),
  setequal(master$dbaasp_id, metrics$dbaasp_id),
  all(rama$dbaasp_id %in% metrics$dbaasp_id)
)

idx <- match(metrics$dbaasp_id, master$dbaasp_id)

stopifnot(
  all(metrics$sequence == master$sequence[idx]),
  all(metrics$sequence_length ==
        master$sequence_length[idx]),
  all(metrics$af3_group == master$af3_group[idx])
)

metrics$structural_class <- factor(
  metrics$structural_class,
  levels = CLASS_LEVELS
)

stopifnot(
  !anyNA(metrics$structural_class),
  all(
    as.integer(table(metrics$structural_class)) ==
      EXPECTED_CLASSES
  )
)

cat("POPULATION_INTEGRITY: PASS\n")

# ==================================================
# Metric integrity
# ==================================================

confidence_columns <- c(
  "mean_atom_plddt",
  "mean_ca_plddt",
  "median_ca_plddt",
  "min_ca_plddt"
)

for (column in confidence_columns) {

  x <- metrics[[column]]

  stopifnot(
    all(is.finite(x)),
    all(x >= 0 & x <= 100)
  )
}

fraction_columns <- c(
  "fraction_ca_plddt_below_50",
  "fraction_ca_plddt_below_70",
  "fraction_ca_plddt_above_90",
  "fraction_disordered",
  "ptm"
)

for (column in fraction_columns) {

  x <- metrics[[column]]

  stopifnot(
    all(is.finite(x)),
    all(x >= 0 & x <= 1)
  )
}

stopifnot(
  all(metrics$has_clash %in% c(0, 1)),
  all(
    is.na(metrics$mean_pae_offdiagonal) ==
      (metrics$sequence_length == 1)
  ),
  all(metrics$mean_pae_offdiagonal >= 0,
      na.rm = TRUE)
)

# Ramachandran accounting

rama_counts <- tabulate(
  match(rama$dbaasp_id, metrics$dbaasp_id),
  nbins = nrow(metrics)
)

stopifnot(
  nrow(rama) == summary$ramachandran_pairs,
  all(rama_counts == metrics$n_ramachandran_pairs),
  all(rama_counts <= pmax(
    metrics$sequence_length - 2, 0
  )),
  !anyDuplicated(
    rama[, c("dbaasp_id", "residue_index")]
  ),
  all(is.finite(rama$phi)),
  all(is.finite(rama$psi)),
  all(abs(rama$phi) <= 180.0001),
  all(abs(rama$psi) <= 180.0001)
)

cat("METRIC_INTEGRITY: PASS\n")

# ==================================================
# Representative PAE validation
# ==================================================

representative <- summary$representative_peptide

example <- metrics[
  metrics$dbaasp_id == representative,
]

L <- example$sequence_length

stopifnot(
  nrow(example) == 1,
  nrow(pae) == L^2,
  all(pae$dbaasp_id == representative),
  all(is.finite(pae$pae)),
  all(pae$pae >= 0),
  setequal(pae$aligned_residue, seq_len(L)),
  setequal(pae$evaluated_residue, seq_len(L)),
  !anyDuplicated(
    pae[, c("aligned_residue", "evaluated_residue")]
  )
)

offdiag <- pae$pae[
  pae$aligned_residue != pae$evaluated_residue
]

stopifnot(
  abs(
    mean(offdiag) -
      example$mean_pae_offdiagonal
  ) < 1e-6
)

# Correct the original Python CSV axis labels:
# AF3 PAE[i,j] aligns on i and evaluates j.

pae_corrected <- data.frame(
  dbaasp_id = pae$dbaasp_id,
  aligned_residue = pae$evaluated_residue,
  evaluated_residue = pae$aligned_residue,
  pae = pae$pae
)

save_table(
  pae_corrected,
  "representative_pae_corrected.csv"
)

cat("REPRESENTATIVE_PAE: PASS\n")

# ==================================================
# A. Overall and class-level statistics
# ==================================================

variables <- c(
  "mean_atom_plddt",
  "mean_ca_plddt",
  "median_ca_plddt",
  "min_ca_plddt",
  "mean_pae_offdiagonal",
  "ptm",
  "fraction_disordered",
  "fraction_ca_plddt_below_50",
  "fraction_ca_plddt_below_70",
  "fraction_ca_plddt_above_90"
)

statistics <- list()

for (variable in variables) {

  statistics[[length(statistics) + 1]] <-
    describe(
      metrics[[variable]],
      variable,
      "All peptides"
    )

  for (group in CLASS_LEVELS) {

    subset <- metrics[
      metrics$structural_class == group,
    ]

    statistics[[length(statistics) + 1]] <-
      describe(
        subset[[variable]],
        variable,
        group
      )
  }
}

statistics <- do.call(rbind, statistics)

save_table(
  statistics,
  "af3_descriptive_statistics.csv"
)

# ==================================================
# B. Peptide-level confidence categories
# ==================================================

metrics$confidence_category <- cut(
  metrics$mean_atom_plddt,
  breaks = c(-Inf, 50, 70, 90, Inf),
  labels = c(
    "Very low",
    "Low",
    "Confident",
    "Very high"
  ),
  right = FALSE
)

confidence <- as.data.frame(
  table(
    metrics$structural_class,
    metrics$confidence_category
  )
)

names(confidence) <- c(
  "structural_class",
  "confidence_category",
  "count"
)

confidence$percentage <- ave(
  confidence$count,
  confidence$structural_class,
  FUN = function(x) 100 * x / sum(x)
)

stopifnot(sum(confidence$count) == EXPECTED)

save_table(
  confidence,
  "af3_confidence_categories.csv"
)

# ==================================================
# C. Length dependence
# ==================================================

correlation_table <- do.call(
  rbind,
  lapply(
    c(
      "mean_atom_plddt",
      "mean_ca_plddt",
      "mean_pae_offdiagonal",
      "ptm"
    ),
    function(variable) {

      valid <- is.finite(metrics[[variable]])

      data.frame(
        metric = variable,
        n = sum(valid),
        spearman_rho = cor(
          metrics$sequence_length[valid],
          metrics[[variable]][valid],
          method = "spearman"
        )
      )
    }
  )
)

save_table(
  correlation_table,
  "af3_length_correlations.csv"
)

# ==================================================
# D. Ramachandran coverage
# ==================================================

rama_summary <- data.frame(
  peptides = nrow(metrics),
  peptides_with_angles = sum(rama_counts > 0),
  peptides_without_angles = sum(rama_counts == 0),
  observed_angle_pairs = nrow(rama),
  expected_internal_residues = sum(
    pmax(metrics$sequence_length - 2, 0)
  ),
  glycine_angle_pairs = sum(rama$amino_acid == "G"),
  proline_angle_pairs = sum(rama$amino_acid == "P")
)

save_table(
  rama_summary,
  "ramachandran_summary.csv"
)

# ==================================================
# E. AF3 clash indicator
# ==================================================

clashes <- as.data.frame(
  table(
    metrics$structural_class,
    factor(metrics$has_clash, levels = c(0, 1))
  )
)

names(clashes) <- c(
  "structural_class",
  "has_clash",
  "count"
)

save_table(
  clashes,
  "af3_clash_summary.csv"
)

# ==================================================
# Final summary and provenance
# ==================================================

outputs <- c(
  "representative_pae_corrected.csv",
  "af3_descriptive_statistics.csv",
  "af3_confidence_categories.csv",
  "af3_length_correlations.csv",
  "ramachandran_summary.csv",
  "af3_clash_summary.csv"
)

output_hashes <- setNames(
  as.list(vapply(
    file.path(DATA, outputs),
    sha256,
    character(1)
  )),
  outputs
)

result <- list(
  status = "PASS",
  dataset_version = "v1",
  peptide_count = nrow(metrics),
  mean_atom_plddt = mean(metrics$mean_atom_plddt),
  median_atom_plddt = median(metrics$mean_atom_plddt),
  mean_ca_plddt = mean(metrics$mean_ca_plddt),
  median_ca_plddt = median(metrics$mean_ca_plddt),
  mean_pae = mean(
    metrics$mean_pae_offdiagonal,
    na.rm = TRUE
  ),
  peptides_with_defined_pae = sum(
    !is.na(metrics$mean_pae_offdiagonal)
  ),
  peptides_with_af3_clash = sum(metrics$has_clash == 1),
  ramachandran_pairs = nrow(rama),
  representative_peptide = representative,
  representative_length = L,
  extraction_summary_sha256 = sha256(
    file.path(DATA, "summary.json")
  ),
  output_sha256 = output_hashes
)

write_json(
  result,
  file.path(DATA, "descriptive_summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE,
  digits = 10
)

print(statistics, row.names = FALSE)

print(correlation_table, row.names = FALSE)

print(rama_summary, row.names = FALSE)

cat(
  toJSON(result, pretty = TRUE, auto_unbox = TRUE),
  "\n"
)

cat("AF3_DESCRIPTIVE_STATISTICS: PASS\n")
