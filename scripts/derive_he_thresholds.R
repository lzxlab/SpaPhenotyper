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
output_path <- get_arg("--out")
mif_lymphoid_column <- get_arg("--mif-lymphoid-col", "mif_lymphoid_score")
he_lymphoid_column <- get_arg("--he-lymphoid-col")
mif_lymphoid_cutoff <- get_arg("--mif-lymphoid-cutoff")
mif_lecaf_column <- get_arg("--mif-lecaf-col", "mif_le_caf_score")
he_lecaf_column <- get_arg("--he-lecaf-col", "LE_CAF_Enrichment")
mif_lecaf_cutoff <- get_arg("--mif-lecaf-cutoff")
min_samples <- as.integer(get_arg("--min-samples", "20"))

if (is.null(input_path) || is.null(output_path)) {
  stop("Required: --input <paired.csv> --out <thresholds.csv>")
}
if (is.null(he_lymphoid_column)) {
  stop(
    "Required: --he-lymphoid-col <column>. ",
    "Use the actual feature passed to threshold transport, such as ",
    "LSS_10 for the study workflow."
  )
}
if (is.null(mif_lymphoid_cutoff) || is.null(mif_lecaf_cutoff)) {
  stop(
    "Required: --mif-lymphoid-cutoff and --mif-lecaf-cutoff. ",
    "Do not infer or substitute the IMC cutoffs."
  )
}

paired <- fread(input_path)
required <- c(
  "slide_id",
  mif_lymphoid_column,
  he_lymphoid_column,
  mif_lecaf_column,
  he_lecaf_column
)
missing_columns <- setdiff(required, names(paired))
if (length(missing_columns) > 0L) {
  stop("Missing columns: ", paste(missing_columns, collapse = ", "))
}

fit_branch <- function(
    data,
    mif_column,
    he_column,
    mif_cutoff,
    branch,
    minimum_n) {
  work <- data[
    is.finite(get(mif_column)) & is.finite(get(he_column)),
    .(
      mif_value = as.numeric(get(mif_column)),
      he_value = as.numeric(get(he_column))
    )
  ]
  if (nrow(work) < minimum_n) {
    stop(
      "Branch ", branch, " has ", nrow(work), " paired samples; ",
      "at least ", minimum_n, " are required."
    )
  }
  fit <- lm(he_value ~ mif_value, data = work)
  intercept <- unname(coef(fit)[[1]])
  slope <- unname(coef(fit)[[2]])
  if (!is.finite(intercept) || !is.finite(slope)) {
    stop("Non-finite calibration coefficients for branch ", branch)
  }
  r_squared <- summary(fit)$r.squared
  spearman_rho <- suppressWarnings(
    cor(
      work$mif_value,
      work$he_value,
      method = "spearman",
      use = "complete.obs"
    )
  )
  data.table(
    branch = branch,
    mif_feature_column = mif_column,
    he_feature_column = he_column,
    mif_cutoff = as.numeric(mif_cutoff),
    he_intercept = intercept,
    he_slope = slope,
    he_transferred_cutoff = intercept + slope * as.numeric(mif_cutoff),
    n_calibration_samples = nrow(work),
    r_squared = r_squared,
    spearman_rho = spearman_rho
  )
}

thresholds <- rbindlist(
  list(
    fit_branch(
      paired,
      mif_lymphoid_column,
      he_lymphoid_column,
      mif_lymphoid_cutoff,
      "lymphoid_branch",
      min_samples
    ),
    fit_branch(
      paired,
      mif_lecaf_column,
      he_lecaf_column,
      mif_lecaf_cutoff,
      "stromal_branch",
      min_samples
    )
  ),
  use.names = TRUE
)

dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
fwrite(thresholds, output_path)
cat("Threshold table:", output_path, "\n")
