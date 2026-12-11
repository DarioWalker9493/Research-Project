library(jsonlite)

# ==================================================
# Configuration
# ==================================================

ROOT <- "artifacts/homology_split/v1"

MASTER <- file.path(
  ROOT, "master_population.csv"
)

MASTER_SUMMARY <- file.path(
  ROOT, "master_population_summary.json"
)

OBSERVATIONS <- paste0(
  "data/processed/",
  "mic_gram_canonical_homology_v1_population.csv"
)

AF3 <- paste0(
  "artifacts/alphafold3/",
  "af3_final_qc_manifest.csv"
)

OUTPUT <- file.path(
  ROOT, "descriptive_statistics"
)

dir.create(
  OUTPUT,
  recursive = TRUE,
  showWarnings = FALSE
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

  hash <- strsplit(
    result[1], "\\s+"
  )[[1]][1]

  stopifnot(
    grepl("^[a-f0-9]{64}$", hash)
  )

  hash
}

read_data <- function(path) {

  read.csv(
    path,
    colClasses = "character",
    na.strings = character(0),
    check.names = FALSE
  )
}

save_table <- function(df, filename) {

  write.csv(
    df,
    file.path(OUTPUT, filename),
    row.names = FALSE
  )
}

frequency <- function(values, column, filename) {

  stopifnot(
    length(values) > 0,
    !anyNA(values)
  )

  counts <- table(values)

  result <- data.frame(
    category = names(counts),
    count = as.integer(counts),
    percentage = (
      100 * as.integer(counts) / length(values)
    )
  )

  names(result)[1] <- column

  stopifnot(
    sum(result$count) == length(values)
  )

  save_table(result, filename)

  result
}

describe <- function(x) {

  stopifnot(
    length(x) > 0,
    all(is.finite(x))
  )

  list(
    count = length(x),
    mean = mean(x),
    sd = sd(x),
    min = min(x),
    q1 = unname(quantile(x, 0.25)),
    median = median(x),
    q3 = unname(quantile(x, 0.75)),
    max = max(x)
  )
}

as_boolean <- function(x) {

  x <- tolower(trimws(x))

  stopifnot(
    all(x %in% c(
      "true", "false", "1", "0"
    ))
  )

  x %in% c("true", "1")
}

# ==================================================
# Input integrity
# ==================================================

release <- fromJSON(MASTER_SUMMARY)

stopifnot(
  release$status == "PASS",

  sha256(MASTER) ==
    release$output_sha256[[MASTER]],

  sha256(OBSERVATIONS) ==
    release$output_sha256[[OBSERVATIONS]],

  sha256(AF3) ==
    release$source_sha256[[AF3]]
)

master <- read_data(MASTER)

obs <- read_data(OBSERVATIONS)

af3 <- read_data(AF3)

stopifnot(
  nrow(master) == release$peptide_count,

  nrow(obs) == release$mic_observations,

  !anyDuplicated(master$dbaasp_id),

  !anyDuplicated(master$sequence),

  !anyDuplicated(af3$dbaasp_id),

  setequal(
    master$dbaasp_id,
    obs$dbaasp_id
  ),

  all(
    master$gnn_screen_status == "SCREEN_PASS"
  ),

  all(
    startsWith(master$xtb_qc_status, "QC_PASS")
  ),

  all(
    master$provenance_status == "PASS"
  ),

  all(
    nzchar(trimws(obs$ncbi_species))
  )
)

cat("INPUT_INTEGRITY: PASS\n")

# ==================================================
# Peptide-level chemistry annotations
# ==================================================

chemistry <- unique(
  obs[, c(
    "dbaasp_id",
    "disulfide_bond_count",
    "n_terminal_modified",
    "c_terminal_modified"
  )]
)

stopifnot(
  !anyDuplicated(chemistry$dbaasp_id)
)

peptides <- merge(
  master,
  chemistry,
  by = "dbaasp_id",
  all.x = TRUE,
  sort = FALSE
)

stopifnot(
  nrow(peptides) == nrow(master)
)

lengths <- as.integer(
  peptides$sequence_length
)

stopifnot(
  all(lengths >= 1),

  all(
    lengths == nchar(peptides$sequence)
  )
)

bonds <- as.numeric(
  peptides$disulfide_bond_count
)

stopifnot(
  all(is.finite(bonds)),
  all(bonds >= 0),
  all(bonds == floor(bonds))
)

n_mod <- as_boolean(
  peptides$n_terminal_modified
)

c_mod <- as_boolean(
  peptides$c_terminal_modified
)

# ==================================================
# A. Dataset curation
# ==================================================

flow <- data.frame(

  stage = c(
    "Canonical peptide dataset",
    "AF3 QC-pass cohort",
    "GFN2-xTB/DFT\nQC-approved benchmark"
  ),

  peptide_count = c(

    length(unique(af3$dbaasp_id)),

    length(unique(
      af3$dbaasp_id[
        af3$gnn_screen_status == "SCREEN_PASS"
      ]
    )),

    nrow(peptides)
  )
)

flow$retained_percentage <- (
  100 * flow$peptide_count /
    flow$peptide_count[1]
)

stopifnot(
  all(diff(flow$peptide_count) <= 0)
)

save_table(
  flow,
  "dataset_flow.csv"
)

# ==================================================
# B. Complete sequence-length distribution
# ==================================================

length_distribution <- frequency(

  factor(
    lengths,
    levels = seq_len(max(lengths)),
    ordered = TRUE
  ),

  "sequence_length",

  "sequence_lengths.csv"
)

# ==================================================
# Peptide size classes
#
# S:      1-10
# M:     11-20
# L:     21-30
# XL:    31-40
# XXL:   41-50
# >XXL:    >50
# ==================================================

size_classes <- cut(

  lengths,

  breaks = c(
    0, 10, 20, 30, 40, 50, Inf
  ),

  labels = c(
    "S", "M", "L", "XL", "XXL", ">XXL"
  ),

  right = TRUE,

  ordered_result = TRUE
)

stopifnot(
  !anyNA(size_classes)
)

size_distribution <- frequency(

  size_classes,

  "size_class",

  "peptide_size_classes.csv"
)

size_distribution$length_interval <- c(
  "1-10",
  "11-20",
  "21-30",
  "31-40",
  "41-50",
  ">50"
)

save_table(
  size_distribution,
  "peptide_size_classes.csv"
)

stopifnot(
  sum(size_distribution$count) ==
    nrow(peptides)
)

# ==================================================
# C. Structural classes
# ==================================================

class_mapping <- c(

  simple_backbone_unmodified =
    "Unmodified backbone",

  simple_backbone_terminal_modified =
    "Terminally modified backbone",

  disulfide =
    "Disulfide-containing"
)

structural_classes <- unname(
  class_mapping[peptides$af3_group]
)

stopifnot(
  !anyNA(structural_classes)
)

structural_distribution <- frequency(

  factor(
    structural_classes,
    levels = unname(class_mapping)
  ),

  "structural_class",

  "structural_classes.csv"
)

# ==================================================
# Terminal modifications
# ==================================================

terminal_class <- ifelse(

  n_mod & c_mod,

  "Both termini",

  ifelse(

    n_mod,

    "N-terminal only",

    ifelse(
      c_mod,
      "C-terminal only",
      "None"
    )
  )
)

terminal_distribution <- frequency(

  factor(
    terminal_class,
    levels = c(
      "None",
      "N-terminal only",
      "C-terminal only",
      "Both termini"
    )
  ),

  "terminal_modification",

  "terminal_modifications.csv"
)

# ==================================================
# Disulfide bond counts
# ==================================================

disulfide_distribution <- frequency(

  factor(
    bonds,
    levels = 0:max(bonds)
  ),

  "disulfide_bond_count",

  "disulfide_bond_counts.csv"
)

# ==================================================
# D. Experimental coverage
# ==================================================

obs_counts <- table(
  obs$dbaasp_id
)

observed <- as.integer(
  obs_counts[peptides$dbaasp_id]
)

stopifnot(
  all(
    observed ==
      as.integer(
        peptides$mic_observation_count
      )
  ),

  sum(observed) == nrow(obs)
)

observation_distribution <- frequency(

  factor(
    observed,
    levels = seq_len(max(observed))
  ),

  "mic_observation_count",

  "observations_per_peptide.csv"
)

# ==================================================
# Bacterial species distribution
# ==================================================

species_distribution <- frequency(

  obs$ncbi_species,

  "species",

  "species_distribution.csv"
)

species_distribution <- species_distribution[
  order(
    -species_distribution$count,
    species_distribution$species
  ),
]

save_table(
  species_distribution,
  "species_distribution.csv"
)

# ==================================================
# Gram classification
# ==================================================

gram <- obs$gram_stain

gram[trimws(gram) == ""] <- "Unknown"

gram_distribution <- frequency(

  gram,

  "gram",

  "gram_distribution.csv"
)

# ==================================================
# MIC target distribution
# ==================================================

mic <- as.numeric(
  obs$log10_mic_ug_ml
)

stopifnot(
  all(is.finite(mic))
)

bin_width <- 0.25

edges <- seq(

  floor(min(mic) / bin_width) *
    bin_width,

  ceiling(max(mic) / bin_width) *
    bin_width + bin_width,

  by = bin_width
)

mic_hist <- hist(

  mic,

  breaks = edges,

  plot = FALSE,

  right = FALSE,

  include.lowest = TRUE
)

stopifnot(
  sum(mic_hist$counts) == nrow(obs)
)

save_table(

  data.frame(

    bin_left = head(edges, -1),

    bin_right = tail(edges, -1),

    count = mic_hist$counts
  ),

  "mic_distribution.csv"
)

# ==================================================
# Summary and reproducibility
# ==================================================

source_files <- c(

  MASTER,

  MASTER_SUMMARY,

  OBSERVATIONS,

  AF3
)

output_files <- file.path(

  OUTPUT,

  c(
    "dataset_flow.csv",
    "sequence_lengths.csv",
    "peptide_size_classes.csv",
    "structural_classes.csv",
    "terminal_modifications.csv",
    "disulfide_bond_counts.csv",
    "observations_per_peptide.csv",
    "mic_distribution.csv",
    "species_distribution.csv",
    "gram_distribution.csv"
  )
)

summary <- list(

  dataset_version = "v1",

  population = release$population_definition,

  dft_final_qc_status =
    release$dft_final_qc_status,

  peptide_count = nrow(peptides),

  unique_sequences =
    length(unique(peptides$sequence)),

  mic_observations = nrow(obs),

  bacterial_species =
    length(unique(obs$ncbi_species)),

  retained_mic_percentage = (
    100 * nrow(obs) /
      release$original_mic_observations
  ),

  sequence_length = describe(lengths),

  mic_observations_per_peptide =
    describe(observed),

  log10_mic_ug_ml = describe(mic),

  peptide_size_classes =
    size_distribution,

  structural_classes =
    structural_distribution,

  terminal_modifications =
    terminal_distribution,

  disulfide_bond_counts =
    disulfide_distribution,

  peptides_with_disulfide_bonds =
    sum(bonds > 0),

  total_disulfide_bonds =
    sum(bonds),

  n_terminally_modified =
    sum(n_mod),

  c_terminally_modified =
    sum(c_mod),

  any_terminal_modification =
    sum(n_mod | c_mod),

  source_sha256 = setNames(

    as.list(
      vapply(source_files, sha256, "")
    ),

    source_files
  ),

  output_sha256 = setNames(

    as.list(
      vapply(output_files, sha256, "")
    ),

    basename(output_files)
  ),

  status = "PASS"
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

# ==================================================
# Console summary
# ==================================================

cat("\n===== DATASET SUMMARY =====\n")

cat(
  toJSON(
    summary,
    pretty = TRUE,
    auto_unbox = TRUE
  )
)

cat("\n\n===== SIZE CLASSES =====\n")
print(size_distribution)

cat("\n===== STRUCTURAL CLASSES =====\n")
print(structural_distribution)

cat("\n===== TERMINAL MODIFICATIONS =====\n")
print(terminal_distribution)

cat("\n===== DISULFIDE BONDS =====\n")
print(disulfide_distribution)

cat("\n===== GRAM CLASSIFICATION =====\n")
print(gram_distribution)

cat("\n===== TOP 15 BACTERIAL SPECIES =====\n")
print(head(species_distribution, 15))

cat("\nDATASET_DESCRIPTIVE_STATISTICS: PASS\n")
