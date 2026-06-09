#!/usr/bin/env Rscript

# -----------------------------------------------------------------------------
# Usage:
#   Rscript covbat-gam.R <input.csv> <output.csv> <clinical.csv> <clinical_column>
#
# Example:
#   Rscript covbat-gam.R \
#     rfmri_HCP2016FS_full_corr.csv \
#     rfmri_HCP2016FS_full_corr_covbat_gam.csv \
#     Freeze7_hamd_subset_1rowpp.csv \
#     hamd_hamd_total
#
# What this script does:
#   1. Reads the IDP input file and the clinical metadata file.
#   2. Keeps only the clinical columns needed for harmonization/output:
#        mr_id, interview_age, sex, ndar_subject01_phenotype,
#        subjectkey, and the user-specified clinical column.
#   3. Merges clinical information into the IDP file by mr_id.
#   4. Cleans rows/features before CovBat-GAM:
#        - drops rows missing study, age, sex, or clinical score
#        - drops features with missing/non-finite values
#        - drops zero-variance features
#   5. Runs CovBat-GAM using:
#        y ~ s(interview_age, k = 5) + sex + clinical_column
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(ComBatFamily)
  library(mgcv)
  library(readr)
  library(dplyr)
})

run_covbat_gam <- function(in_path, out_path, clinical_path, clinical_col) {

  # ---------------------------------------------------------------------------
  # 1) Read files and standardize column names
  # ---------------------------------------------------------------------------
  idp_df <- read_csv(in_path, show_col_types = FALSE)
  clinical_df <- read_csv(clinical_path, show_col_types = FALSE)

  names(idp_df) <- trimws(names(idp_df))
  names(clinical_df) <- trimws(names(clinical_df))

  # ---------------------------------------------------------------------------
  # 2) Validate required columns
  # ---------------------------------------------------------------------------
  required_idp_cols <- c("mr_id", "study", "src_subject_id")
  missing_idp_cols <- setdiff(required_idp_cols, names(idp_df))
  if (length(missing_idp_cols) > 0) {
    stop(
      "Input CSV is missing required column(s): ",
      paste(missing_idp_cols, collapse = ", ")
    )
  }

  required_clinical_cols <- c(
    "mr_id",
    "interview_age",
    "sex",
    "ndar_subject01_phenotype",
    "subjectkey",
    clinical_col
  )
  missing_clinical_cols <- setdiff(required_clinical_cols, names(clinical_df))
  if (length(missing_clinical_cols) > 0) {
    stop(
      "Clinical CSV is missing required column(s): ",
      paste(missing_clinical_cols, collapse = ", ")
    )
  }

  # ---------------------------------------------------------------------------
  # 3) Keep only needed clinical columns and prepare merge key
  # ---------------------------------------------------------------------------
  clinical_keep_cols <- unique(required_clinical_cols)

  clinical_use <- clinical_df |>
    select(all_of(clinical_keep_cols)) |>
    mutate(mr_id = as.character(mr_id))

  idp_df <- idp_df |>
    mutate(mr_id = as.character(mr_id))

  # Stop if clinical.csv has duplicate mr_id rows; this prevents accidental
  # row duplication in the merged IDP table.
  duplicated_mr_ids <- clinical_use |>
    count(mr_id, name = "n") |>
    filter(n > 1)

  if (nrow(duplicated_mr_ids) > 0) {
    preview_ids <- head(duplicated_mr_ids$mr_id, 10)
    stop(
      "Clinical CSV contains duplicated mr_id values. ",
      "Please resolve duplicates before running. Example mr_id(s): ",
      paste(preview_ids, collapse = ", ")
    )
  }

  # ---------------------------------------------------------------------------
  # 4) Merge clinical information into IDP data by mr_id
  # ---------------------------------------------------------------------------

  # Diagnostic: show unmatched mr_ids before merging
  only_in_idp      <- setdiff(idp_df$mr_id, clinical_use$mr_id)
  only_in_clinical <- setdiff(clinical_use$mr_id, idp_df$mr_id)
  if (length(only_in_idp) > 0) {
    message("⚠ ", length(only_in_idp),
            " IDP mr_id(s) have no match in clinical file. First few: ",
            paste(head(only_in_idp, 5), collapse = ", "))
  }
  if (length(only_in_clinical) > 0) {
    message("ℹ ", length(only_in_clinical),
            " clinical mr_id(s) have no match in IDP file (will be ignored).")
  }

  # NOTE: variable renamed from 'df' to 'dat' throughout to avoid masking
  # stats::df() (the F-distribution function), which caused the cryptic
  # "object of type 'closure' is not subsettable" error.
  dat <- idp_df |>
    left_join(clinical_use, by = "mr_id")

  unmatched_n <- sum(is.na(dat$interview_age) & is.na(dat$sex) & is.na(dat[[clinical_col]]))
  if (unmatched_n > 0) {
    message("⚠ Rows with no apparent clinical match after mr_id merge: ", unmatched_n)
  }

  # ---------------------------------------------------------------------------
  # 5) Clean covariates and remove incomplete model rows
  # ---------------------------------------------------------------------------

  # Diagnostic: show raw sex values before recoding
  cat("=== Raw sex values in clinical file (before recode) ===\n")
  print(table(dat$sex, useNA = "always"))

  dat <- dat |>
    mutate(
      study        = as.factor(study),
      interview_age = as.numeric(interview_age),
      # Recode sex: handles "M"/"Male"/"1" -> 1, "F"/"Female"/"2" -> 2,
      # and falls back to direct numeric coercion for any other encoding.
      sex = case_when(
        tolower(trimws(as.character(sex))) %in% c("m", "male")      ~ 1,
        tolower(trimws(as.character(sex))) %in% c("f", "female")    ~ 2,
        tolower(trimws(as.character(sex))) %in% c("o", "other", "x") ~ NA_real_,
        TRUE ~ suppressWarnings(as.numeric(as.character(sex)))
      )
    )

  dat[[clinical_col]] <- as.numeric(dat[[clinical_col]])

  # Diagnostic: confirm sex values after recode
  cat("=== Sex values after recode (should be 1/2/NA only) ===\n")
  print(table(dat$sex, useNA = "always"))

  n_before_model_row_clean <- nrow(dat)
  dat <- dat |>
    filter(
      !is.na(study),
      !is.na(interview_age),
      is.finite(interview_age),
      !is.na(sex),
      is.finite(sex),
      !is.na(.data[[clinical_col]]),
      is.finite(.data[[clinical_col]])
    )
  n_after_model_row_clean <- nrow(dat)

  dropped_rows <- n_before_model_row_clean - n_after_model_row_clean
  if (dropped_rows > 0) {
    message(
      "⚠ Dropped ", dropped_rows,
      " row(s) missing/non-finite study, interview_age, sex, or ", clinical_col, "."
    )
  } else {
    message("✅ No rows dropped for missing/non-finite model covariates.")
  }

  if (nrow(dat) == 0) {
    stop("No rows remain after covariate cleaning.")
  }

  # ---------------------------------------------------------------------------
  # 6) Identify features; exclude metadata and merged clinical fields
  # ---------------------------------------------------------------------------
  ndar_cols <- grep("^ndar_.*phenotype$", names(dat), value = TRUE, ignore.case = TRUE)

  meta_cols <- unique(c(
    "mr_id",
    "study",
    "src_subject_id",
    "source_dataset",          # non-numeric IDP metadata column
    "subjectkey",
    "ndar_subject01_phenotype",
    ndar_cols,
    "interview_age",
    "sex",
    clinical_col
  ))

  feature_cols <- setdiff(names(dat), meta_cols)
  if (length(feature_cols) == 0) {
    stop("No IDP feature columns were found after excluding metadata/covariates.")
  }

  # Auto-exclude any remaining non-numeric columns (e.g. unexpected metadata)
  # instead of hard-stopping, so the script is robust to extra string columns.
  non_numeric_features <- feature_cols[!vapply(dat[feature_cols], is.numeric, logical(1))]
  if (length(non_numeric_features) > 0) {
    message(
      "⚠ Excluded ", length(non_numeric_features),
      " non-numeric column(s) from features: ",
      paste(non_numeric_features, collapse = ", ")
    )
    feature_cols <- setdiff(feature_cols, non_numeric_features)
  }

  if (length(feature_cols) == 0) {
    stop("No numeric feature columns remain after excluding non-numeric columns.")
  }

  # ---------------------------------------------------------------------------
  # 7) Remove features with missing/non-finite values
  # ---------------------------------------------------------------------------
  non_finite_features <- feature_cols[vapply(
    dat[feature_cols],
    function(v) any(is.na(v) | !is.finite(v)),
    logical(1)
  )]

  if (length(non_finite_features) > 0) {
    message(
      "⚠ Removed ", length(non_finite_features),
      " feature(s) with missing or non-finite values."
    )
    feature_cols <- setdiff(feature_cols, non_finite_features)
  } else {
    message("✅ No feature columns contained missing/non-finite values.")
  }

  if (length(feature_cols) == 0) {
    stop("No feature columns remain after removing missing/non-finite features.")
  }

  # ---------------------------------------------------------------------------
  # 8) Remove zero-variance features
  # ---------------------------------------------------------------------------
  zero_var_features <- feature_cols[vapply(
    dat[feature_cols],
    function(v) {
      v_var <- var(v, na.rm = TRUE)
      is.na(v_var) || v_var == 0
    },
    logical(1)
  )]

  if (length(zero_var_features) > 0) {
    message(
      "⚠ Removed ", length(zero_var_features),
      " zero-variance feature(s)."
    )
    feature_cols <- setdiff(feature_cols, zero_var_features)
  } else {
    message("✅ No zero-variance feature columns found.")
  }

  if (length(feature_cols) == 0) {
    stop("No feature columns remain after removing zero-variance features.")
  }

  # ---------------------------------------------------------------------------
  # 9) Build CovBat-GAM inputs
  # ---------------------------------------------------------------------------
  X      <- as.matrix(dat[feature_cols])
  batch  <- dat$study
  covars <- dat[, c("interview_age", "sex", clinical_col)]

  form <- as.formula(
    paste0("y ~ s(interview_age, k = 5) + sex + `", clinical_col, "`")
  )

  message("Running CovBat-GAM on ", nrow(X), " rows and ", ncol(X), " feature(s)...")

  fit <- covfam(
    data        = X,
    bat         = batch,
    covar       = covars,
    model       = mgcv::gam,
    formula     = form,
    percent.var = 0.95,
    eb          = TRUE,
    std.var     = TRUE
  )

  dat[feature_cols] <- fit$dat.covbat

  # ---------------------------------------------------------------------------
  # 10) Write harmonized output
  # ---------------------------------------------------------------------------
  output_meta_cols <- unique(c(
    "mr_id",
    "study",
    "src_subject_id",
    "subjectkey",
    "ndar_subject01_phenotype",
    "interview_age",
    "sex",
    clinical_col
  ))

  out_cols <- c(intersect(output_meta_cols, names(dat)), feature_cols)
  write_csv(dat[, out_cols], out_path)

  cat("✅ Saved CovBat-GAM harmonized file to:", out_path, "\n")
  cat("   Final rows:", nrow(dat), "\n")
  cat("   Harmonized features:", length(feature_cols), "\n")
}

# -----------------------------------------------------------------------------
# Command-line arguments
# -----------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 4) {
  stop(
    "Usage: Rscript covbat-gam.R <input.csv> <output.csv> <clinical.csv> <clinical_column>\n",
    "Example: Rscript covbat-gam.R idps.csv idps_covbat.csv clinical.csv hamd_hamd_total"
  )
}

in_path      <- args[1]
out_path     <- args[2]
clinical_path <- args[3]
clinical_col <- args[4]

if (!nzchar(clinical_col)) {
  stop("<clinical_column> cannot be empty.")
}

run_covbat_gam(in_path, out_path, clinical_path, clinical_col)
