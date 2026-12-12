library(jsonlite)

ROOT <- "artifacts/homology_split/v1"
PARTITION <- file.path(ROOT, "partition_identity60")
CLUSTERS <- file.path(ROOT, "cluster_analysis")

OUTPUT <- file.path(PARTITION, "descriptive_statistics")

MODEL <- paste0(
  "data/processed/",
  "mic_gram_canonical_homology_v1_split60.csv"
)

SPLITS <- c("train", "val", "test")

sha256 <- function(path) {
  stopifnot(file.exists(path))
  result <- system2(
    "sha256sum", shQuote(path), stdout = TRUE
  )
  hash <- strsplit(result[1], "\\s+")[[1]][1]
  stopifnot(grepl("^[a-f0-9]{64}$", hash))
  hash
}

read_table <- function(path) {
  read.csv(
    path,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

describe <- function(x) {
  stopifnot(length(x) > 0, all(is.finite(x)))
  c(
    n = length(x),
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
# Input integrity
# ==================================================

split_path <- file.path(PARTITION, "split_summary.json")

validation_path <- file.path(
  PARTITION, "validation/validation_summary.json"
)

cluster_path <- file.path(
  CLUSTERS, "cluster_analysis_summary.json"
)

split_qc <- fromJSON(split_path)
validation <- fromJSON(validation_path)
cluster_qc <- fromJSON(cluster_path)

stopifnot(
  split_qc$status == "PASS",
  validation$status == "PASS",
  cluster_qc$status == "PASS",
  validation$identity_violations == 0,
  validation$identity_threshold_pct == 60,
  validation$training_species_count == 301,
  validation$total_species_count == 301,
  sha256(split_path) == validation$split_summary_sha256,
  sha256(MODEL) == validation$model_dataset_sha256,
  sha256(MODEL) == split_qc$model_output_sha256
)

for (path in names(split_qc$output_sha256)) {
  stopifnot(
    sha256(path) == split_qc$output_sha256[[path]]
  )
}

for (name in names(cluster_qc$output_sha256)) {
  stopifnot(
    sha256(file.path(CLUSTERS, name)) ==
      cluster_qc$output_sha256[[name]]
  )
}

audit_path <- file.path(
  PARTITION,
  "validation/cross_partition_identity_audit.csv"
)

stopifnot(
  sha256(audit_path) == validation$leakage_audit_sha256
)

peptides <- read_table(file.path(
  PARTITION, "peptide_split_manifest.csv"
))

obs <- read_table(MODEL)

thresholds <- read_table(file.path(
  CLUSTERS, "threshold_comparison.csv"
))

clusters <- read_table(file.path(
  CLUSTERS, "cluster_sizes.csv"
))

partition <- read_table(file.path(
  PARTITION, "partition_summary.csv"
))

coverage <- read_table(file.path(
  PARTITION, "species_coverage.csv"
))

audit <- read_table(audit_path)

stopifnot(
  nrow(peptides) == 8982,
  nrow(obs) == 34746,
  nrow(coverage) == 301,
  !anyDuplicated(peptides$peptide_id),
  !anyDuplicated(peptides$sequence),
  setequal(obs$dbaasp_id, peptides$peptide_id),
  all(coverage$train > 0),
  sum(audit$identity_violations) == 0,
  all(audit$max_global_identity_pct < 60)
)

idx <- match(obs$dbaasp_id, peptides$peptide_id)

stopifnot(
  all(obs$split == peptides$split[idx]),
  all(obs$sequence == peptides$sequence[idx])
)

cat("INPUT_INTEGRITY: PASS\n")

stopifnot(!dir.exists(OUTPUT))

dir.create(OUTPUT, recursive = TRUE)

save_table <- function(df, filename) {
  write.csv(
    df,
    file.path(OUTPUT, filename),
    row.names = FALSE
  )
}

# ==================================================
# A. Threshold comparison and leakage audit
# ==================================================

save_table(thresholds, "threshold_comparison.csv")
save_table(partition, "partition_summary.csv")
save_table(audit, "cross_partition_identity.csv")

cluster60 <- clusters[
  clusters$identity_threshold_pct == 60,
]

stopifnot(
  nrow(cluster60) == 1540,
  sum(cluster60$peptide_count) == 8982,
  max(cluster60$peptide_count) == 4992
)

size_frequency <- as.data.frame(
  table(cluster60$peptide_count)
)

names(size_frequency) <- c(
  "cluster_size", "cluster_count"
)

size_frequency$cluster_size <- as.integer(
  as.character(size_frequency$cluster_size)
)

save_table(
  size_frequency,
  "cluster_size_distribution.csv"
)

# ==================================================
# B. Sequence length distribution
# ==================================================

length_table <- as.data.frame(
  table(
    split = factor(peptides$split, levels = SPLITS),
    sequence_length = factor(
      peptides$sequence_length,
      levels = seq_len(max(peptides$sequence_length))
    )
  )
)

names(length_table)[3] <- "count"

length_table$sequence_length <- as.integer(
  as.character(length_table$sequence_length)
)

length_table$percentage <- 100 * length_table$count /
  ave(length_table$count, length_table$split, FUN = sum)

save_table(
  length_table,
  "sequence_length_by_split.csv"
)

# ==================================================
# C. MIC distribution
# ==================================================

mic <- as.numeric(obs$log10_mic_ug_ml)

stopifnot(all(is.finite(mic)))

MIC_BIN_WIDTH <- 0.25

breaks <- seq(
  floor(min(mic) / MIC_BIN_WIDTH) * MIC_BIN_WIDTH,
  ceiling(max(mic) / MIC_BIN_WIDTH) * MIC_BIN_WIDTH,
  by = MIC_BIN_WIDTH
)

mic_bin <- cut(
  mic,
  breaks = breaks,
  include.lowest = TRUE,
  labels = FALSE
)

stopifnot(!anyNA(mic_bin))

mic_table <- as.data.frame(
  table(
    split = factor(obs$split, levels = SPLITS),
    bin = factor(
      mic_bin,
      levels = seq_len(length(breaks) - 1)
    )
  )
)

names(mic_table)[3] <- "count"

bin_index <- as.integer(
  as.character(mic_table$bin)
)

mic_table$bin_left <- breaks[bin_index]
mic_table$bin_right <- breaks[bin_index + 1]

mic_table$bin_center <- (
  mic_table$bin_left + mic_table$bin_right
) / 2

mic_table$percentage <- 100 * mic_table$count /
  ave(mic_table$count, mic_table$split, FUN = sum)

save_table(
  mic_table,
  "mic_distribution_by_split.csv"
)

# ==================================================
# D. Structural classes
# ==================================================

structure_table <- as.data.frame(
  table(
    split = factor(peptides$split, levels = SPLITS),
    structural_class = peptides$af3_group
  )
)

names(structure_table)[3] <- "count"

structure_table$percentage <- 100 * structure_table$count /
  ave(
    structure_table$count,
    structure_table$split,
    FUN = sum
  )

save_table(
  structure_table,
  "structural_classes_by_split.csv"
)

# ==================================================
# E. Species distribution
# ==================================================

coverage <- coverage[
  order(-coverage$total, coverage$ncbi_species),
]

species_table <- do.call(
  rbind,
  lapply(SPLITS, function(s) {
    data.frame(
      species = coverage$ncbi_species,
      split = s,
      count = coverage[[s]],
      percentage = 100 * coverage[[s]] /
        sum(coverage[[s]])
    )
  })
)

save_table(
  species_table,
  "species_distribution_by_split.csv"
)

# ==================================================
# F. Species overlap
# ==================================================

overlap <- data.frame(
  category = c(
    "Training only",
    "Training + validation",
    "Training + test",
    "All three partitions"
  ),
  count = c(
    sum(coverage$val == 0 & coverage$test == 0),
    sum(coverage$val > 0 & coverage$test == 0),
    sum(coverage$val == 0 & coverage$test > 0),
    sum(coverage$val > 0 & coverage$test > 0)
  )
)

stopifnot(sum(overlap$count) == 301)

save_table(overlap, "species_overlap.csv")

# ==================================================
# G. Detailed descriptive statistics
# ==================================================

descriptive <- do.call(
  rbind,
  lapply(SPLITS, function(s) {

    p <- peptides[peptides$split == s, ]
    o <- obs[obs$split == s, ]

    do.call(
      rbind,
      lapply(
        c("sequence_length", "log10_mic_ug_ml"),
        function(variable) {

          values <- if (variable == "sequence_length") {
            p$sequence_length
          } else {
            o$log10_mic_ug_ml
          }

          data.frame(
            split = s,
            variable = variable,
            as.list(describe(as.numeric(values)))
          )
        }
      )
    )
  })
)

save_table(
  descriptive,
  "descriptive_statistics_by_split.csv"
)

# ==================================================
# Output QC and provenance
# ==================================================

stopifnot(
  sum(length_table$count) == 8982,
  sum(structure_table$count) == 8982,
  sum(mic_table$count) == 34746,
  sum(species_table$count) == 34746,
  sum(partition$peptides) == 8982,
  sum(partition$mic_observations) == 34746
)

files <- list.files(
  OUTPUT, pattern = "\\.csv$", full.names = TRUE
)

stopifnot(length(files) == 10)

hashes <- setNames(
  lapply(files, sha256),
  basename(files)
)

summary <- list(
  status = "PASS",
  identity_threshold_pct = 60,
  peptide_count = 8982,
  mic_observations = 34746,
  species_count = 301,
  training_species_count = 301,
  homology_clusters = 1540,
  largest_cluster = 4992,
  total_pairs_audited = 40333671,
  cross_partition_pairs = sum(audit$cross_partition_pairs),
  identity_violations = sum(audit$identity_violations),
  max_cross_partition_identity_pct = max(
    audit$max_global_identity_pct
  ),
  mic_bin_width = MIC_BIN_WIDTH,
  dft_final_qc = "PENDING",
  partition_summary = partition,
  species_overlap = overlap,
  source_sha256 = list(
    split_summary = sha256(split_path),
    validation_summary = sha256(validation_path),
    cluster_analysis_summary = sha256(cluster_path),
    model_dataset = sha256(MODEL)
  ),
  output_sha256 = hashes
)

write_json(
  summary,
  file.path(OUTPUT, "summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE,
  digits = NA
)

writeLines(
  capture.output(sessionInfo()),
  file.path(OUTPUT, "R_session_info.txt")
)

cat("\n===== PARTITION SUMMARY =====\n")
print(partition, row.names = FALSE)

cat("\n===== SPECIES OVERLAP =====\n")
print(overlap, row.names = FALSE)

cat("\n===== DESCRIPTIVE STATISTICS =====\n")
print(descriptive, row.names = FALSE)

cat("\nHOMOLOGY_DESCRIPTIVE_STATISTICS: PASS\n")
