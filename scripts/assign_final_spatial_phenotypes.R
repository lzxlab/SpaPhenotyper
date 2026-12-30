#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)

get_arg <- function(flag, default = NULL) {
  index <- match(flag, args)
  if (is.na(index) || index == length(args)) {
    return(default)
  }
  args[[index + 1L]]
}

input_path <- get_arg("--input")
threshold_path <- get_arg("--thresholds")
output_path <- get_arg("--out")

lymphoid_phenotype <- get_arg("--lymphoid-phenotype", "SP1_lymphoid")
myeloid_phenotype <- get_arg("--myeloid-phenotype", "SP2_myeloid")
stromal_phenotype <- get_arg("--stromal-phenotype", "SP3_stromal")
require_finite_metrics <- tolower(get_arg("--require-finite-metrics", "true")) == "true"

if (is.null(input_path) || is.null(threshold_path) || is.null(output_path)) {
  stop("Required: --input <slide_metrics.csv> --thresholds <thresholds.csv> --out <phenotypes.csv>")
}

metrics <- fread(input_path, colClasses = list(character = "slide_id"))
if (!nrow(metrics) || anyDuplicated(metrics$slide_id)) stop("Expected one row per slide.")
thresholds <- fread(threshold_path)
if ("spatial_profile" %in% names(thresholds)) {
  expected <- unique(thresholds$spatial_profile)
  if (length(expected) != 1L || !expected %in% c("study","scanner"))
    stop("Expected one spatial profile in the threshold file")
  if ("spatial_profile" %in% names(metrics) && !all(metrics$spatial_profile %in% expected))
    stop("The feature and threshold profiles differ. Recompute with the same configuration.")
  if (!"spatial_profile" %in% names(metrics))
    warning("External scores have no spatial_profile. Check the graph and stromal definitions.")
}

required_threshold_columns <- c(
  "branch",
  "he_feature_column",
  "he_transferred_cutoff"
)
missing_threshold_columns <- setdiff(required_threshold_columns, names(thresholds))
if (length(missing_threshold_columns) > 0L) {
  stop(
    "Threshold table is missing columns: ",
    paste(missing_threshold_columns, collapse = ", ")
  )
}

get_threshold <- function(branch) {
  threshold_frame <- as.data.frame(thresholds)
  row <- threshold_frame[
    as.character(threshold_frame$branch) == branch,
    ,
    drop = FALSE
  ]
  if (nrow(row) != 1L) {
    stop("Expected exactly one threshold row for branch: ", branch)
  }
  if (!is.finite(row$he_transferred_cutoff[[1]])) {
    stop("Non-finite H&E cutoff for branch: ", branch)
  }
  row
}

lymphoid_threshold <- get_threshold("lymphoid_branch")
stromal_threshold <- get_threshold("stromal_branch")
lymphoid_column <- lymphoid_threshold$he_feature_column[[1]]
stromal_column <- stromal_threshold$he_feature_column[[1]]

required_metric_columns <- c("slide_id", lymphoid_column, stromal_column)
missing_metric_columns <- setdiff(required_metric_columns, names(metrics))
if (length(missing_metric_columns) > 0L) {
  stop(
    "Slide metrics are missing columns: ",
    paste(missing_metric_columns, collapse = ", ")
  )
}

lymphoid_values <- as.numeric(metrics[[lymphoid_column]])
stromal_values <- as.numeric(metrics[[stromal_column]])
if (lymphoid_column == "LSS_10" && all(c("n_cells","lymphoid_component_cells_10") %in% names(metrics))) {
  computed <- metrics$lymphoid_component_cells_10 / metrics$n_cells
  if (any(is.finite(lymphoid_values) & (!is.finite(computed) | abs(computed - lymphoid_values) > 1e-8)))
    stop("LSS_10 must equal lymphoid_component_cells_10 / n_cells. Supply unrounded scores.")
}
if (require_finite_metrics) {
  invalid <- !is.finite(lymphoid_values) | !is.finite(stromal_values)
  if (any(invalid)) {
    stop(
      "Non-finite phenotype metrics for slides: ",
      paste(metrics$slide_id[invalid], collapse = ", ")
    )
  }
}

lymphoid_cutoff <- lymphoid_threshold$he_transferred_cutoff[[1]]
stromal_cutoff <- stromal_threshold$he_transferred_cutoff[[1]]

metrics[, lymphoid_branch_positive := lymphoid_values >= ..lymphoid_cutoff]
metrics[, stromal_branch_positive := stromal_values >= ..stromal_cutoff]
metrics[, spatial_phenotype := fcase(
  !is.finite(lymphoid_values), NA_character_,
  lymphoid_branch_positive, lymphoid_phenotype,
  !lymphoid_branch_positive & is.finite(stromal_values) & stromal_branch_positive, stromal_phenotype,
  !is.finite(lymphoid_values) | !is.finite(stromal_values), NA_character_,
  default = myeloid_phenotype
)]
metrics[, phenotype_rule := sprintf(
  "if %s >= %.8f then %s; else if %s >= %.8f then %s; else %s",
  lymphoid_column,
  ..lymphoid_cutoff,
  lymphoid_phenotype,
  stromal_column,
  ..stromal_cutoff,
  stromal_phenotype,
  myeloid_phenotype
)]
metrics[, lymphoid_cutoff := rep(..lymphoid_cutoff, .N)]
metrics[, stromal_cutoff := rep(..stromal_cutoff, .N)]
metrics[, lymphoid_feature_column := lymphoid_column]
metrics[, stromal_feature_column := stromal_column]

dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
fwrite(metrics, output_path, na = "NA")
cat("Final phenotypes:", output_path, "\n")
