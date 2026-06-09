#!/usr/bin/env Rscript

# -----------------------------------------------------------------------------
# Usage:
#   Rscript combat-gam.R <input.csv> <output.csv> <clinical.csv> <clinical_column>
#
# Example:
#   Rscript combat-gam.R \
#     output/5_idp/unharmonized/cleaned/amp_ICA25.csv \
#     output/5_idp/harmonized/combat_gam/amp_ICA25.csv \
#     data/Freeze7_hamd_subset_1rowpp.csv \
#     hamd_hamd_total
#
# What this script does:
#   1. Reads the IDP input file and the clinical metadata file.
#   2. Keeps only the clinical columns needed for harmonization/output:
#        mr_id, interview_age, sex, ndar_subject01_phenotype,
#        subjectkey, and the user-specified clinical column.
#   3. Merges clinical information into the IDP file by mr_id.
#   4. Cleans rows/features before ComBat-GAM:
#        - drops rows missing study, age, sex, or phenotype
#        - median-imputes missing feature values
#        - drops zero-variance and all-NA features
#   5. Fits ComBat-GAM on Control rows only, then applies to Case rows:
#        y ~ s(interview_age, k = 5) + sex
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(ComBatFamily)
  library(mgcv)
  library(readr)
  library(dplyr)
})

# -----------------------------------------------------------------------------
# Phenotype patterns (edit here if your labels differ)
# -----------------------------------------------------------------------------
PHENO_CASE_PAT <- "DISORDERED|CASE|MDD|DEPRESSION|ANXIETY"
PHENO_CTRL_PAT <- "CONTROL"

run_combat_gam <- function(in_path, out_path, clinical_path, clinical_col) {

  # ---------------------------------------------------------------------------
  # 1) Read files and standardize column names
  # ---------------------------------------------------------------------------
  idp_df      <- read_csv(in_path,       show_col_types = FALSE)
  clinical_df <- read_csv(clinical_path, show_col_types = FALSE)

  names(idp_df)      <- trimws(names(idp_df))
  names(clinical_df) <- trimws(names(clinical_df))

  # ---------------------------------------------------------------------------
  # 2) Validate required columns
  # ---------------------------------------------------------------------------
  required_idp_cols <- c("mr_id", "study", "src_subject_id")
  missing_idp_cols  <- setdiff(required_idp_cols, names(idp_df))
  if (length(missing_idp_cols) > 0) {
    stop("Input CSV is missing required column(s): ",
         paste(missing_idp_cols, collapse = ", "))
  }

  required_clinical_cols <- c(
    "mr_id", "interview_age", "sex",
    "ndar_subject01_phenotype", "subjectkey",
    clinical_col
  )
  missing_clinical_cols <- setdiff(required_clinical_cols, names(clinical_df))
  if (length(missing_clinical_cols) > 0) {
    stop("Clinical CSV is missing required column(s): ",
         paste(missing_clinical_cols, collapse = ", "))
  }

  # ---------------------------------------------------------------------------
  # 3) Keep only needed clinical columns and prepare merge key
  # ---------------------------------------------------------------------------
  clinical_use <- clinical_df |>
    select(all_of(unique(required_clinical_cols))) |>
    mutate(mr_id = as.character(mr_id))

  idp_df <- idp_df |>
    mutate(mr_id = as.character(mr_id))

  # Guard against duplicate mr_ids in clinical file
  duplicated_mr_ids <- clinical_use |>
    count(mr_id, name = "n") |>
    filter(n > 1)

  if (nrow(duplicated_mr_ids) > 0) {
    stop("Clinical CSV contains duplicated mr_id values. ",
         "Please resolve duplicates before running. Example mr_id(s): ",
         paste(head(duplicated_mr_ids$mr_id, 10), collapse = ", "))
  }

  # ---------------------------------------------------------------------------
  # 4) Merge clinical information into IDP data by mr_id
  # ---------------------------------------------------------------------------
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

  # NOTE: variable named 'dat' (not 'df') to avoid masking stats::df()
  dat <- idp_df |>
    left_join(clinical_use, by = "mr_id")

  unmatched_n <- sum(
    is.na(dat$interview_age) & is.na(dat$sex) & is.na(dat[[clinical_col]])
  )
  if (unmatched_n > 0) {
    message("⚠ Rows with no apparent clinical match after mr_id merge: ", unmatched_n)
  }

  # ---------------------------------------------------------------------------
  # 5) Clean covariates and map phenotype
  # ---------------------------------------------------------------------------

  # Diagnostic: show raw sex values before recoding
  cat("=== Raw sex values in clinical file (before recode) ===\n")
  print(table(dat$sex, useNA = "always"))

  norm_pheno <- function(x) {
    x <- ifelse(is.na(x), NA, trimws(toupper(as.character(x))))
    dplyr::case_when(
      grepl(PHENO_CTRL_PAT, x) ~ "Control",
      grepl(PHENO_CASE_PAT, x) ~ "Case",
      TRUE                     ~ NA_character_
    )
  }

  dat <- dat |>
    mutate(
      study         = as.factor(study),
      interview_age = suppressWarnings(as.numeric(interview_age)),
      sex = case_when(
        tolower(trimws(as.character(sex))) %in% c("m", "male")   ~ 1,
        tolower(trimws(as.character(sex))) %in% c("f", "female") ~ 2,
        TRUE ~ suppressWarnings(as.numeric(as.character(sex)))
      ),
      phenotype_cc = factor(norm_pheno(ndar_subject01_phenotype),
                            levels = c("Control", "Case"))
    )

  dat[[clinical_col]] <- suppressWarnings(as.numeric(dat[[clinical_col]]))

  # Diagnostic: confirm sex values after recode
  cat("=== Sex values after recode (should be 1/2/NA only) ===\n")
  print(table(dat$sex, useNA = "always"))

  n_before <- nrow(dat)
  dat <- dat |>
    filter(
      !is.na(study),
      !is.na(interview_age), is.finite(interview_age),
      !is.na(sex),           is.finite(sex),
      !is.na(phenotype_cc)
    )
  n_after <- nrow(dat)

  dropped_rows <- n_before - n_after
  if (dropped_rows > 0) {
    message("⚠ Dropped ", dropped_rows,
            " row(s) missing/non-finite study, interview_age, sex, or phenotype.")
  } else {
    message("✅ No rows dropped for missing/non-finite model covariates.")
  }

  if (nrow(dat) == 0) stop("No rows remain after covariate cleaning.")

  # ---------------------------------------------------------------------------
  # 6) Identify features; exclude metadata and clinical fields
  # ---------------------------------------------------------------------------
  ndar_cols <- grep("^ndar_.*phenotype$", names(dat), value = TRUE, ignore.case = TRUE)

  meta_cols <- unique(c(
    "mr_id", "study", "src_subject_id", "subjectkey",
    "ndar_subject01_phenotype", ndar_cols,
    "interview_age", "sex", "phenotype_cc",
    clinical_col
  ))

  feature_cols <- setdiff(names(dat), meta_cols)
  if (length(feature_cols) == 0) {
    stop("No IDP feature columns were found after excluding metadata/covariates.")
  }

  # Coerce all features to numeric
  non_numeric <- feature_cols[!vapply(dat[feature_cols], is.numeric, logical(1))]
  for (cl in non_numeric) {
    dat[[cl]] <- suppressWarnings(as.numeric(dat[[cl]]))
  }

  # ---------------------------------------------------------------------------
  # 7) Feature cleaning: median-impute NA/Inf, drop all-NA features
  # ---------------------------------------------------------------------------
  drop_allna <- c()
  for (cl in feature_cols) {
    v <- dat[[cl]]
    v[!is.finite(v)] <- NA
    med <- median(v, na.rm = TRUE)
    if (is.na(med)) {
      drop_allna <- c(drop_allna, cl)
    } else {
      v[is.na(v)] <- med
      dat[[cl]] <- v
    }
  }

  if (length(drop_allna) > 0) {
    message("⚠ Removed ", length(drop_allna),
            " all-NA feature(s) that could not be imputed.")
    feature_cols <- setdiff(feature_cols, drop_allna)
  } else {
    message("✅ No all-NA feature columns found.")
  }

  if (length(feature_cols) == 0) {
    stop("No feature columns remain after NA imputation step.")
  }

  # ---------------------------------------------------------------------------
  # 8) Remove zero-variance features
  # ---------------------------------------------------------------------------
  zero_var_features <- feature_cols[vapply(
    dat[feature_cols],
    function(v) { v_var <- var(v, na.rm = TRUE); is.na(v_var) || v_var == 0 },
    logical(1)
  )]

  if (length(zero_var_features) > 0) {
    message("⚠ Removed ", length(zero_var_features), " zero-variance feature(s).")
    feature_cols <- setdiff(feature_cols, zero_var_features)
  } else {
    message("✅ No zero-variance feature columns found.")
  }

  if (length(feature_cols) == 0) {
    stop("No feature columns remain after removing zero-variance features.")
  }

  # ---------------------------------------------------------------------------
  # 9) Train (Control) / Apply (Case) split
  # ---------------------------------------------------------------------------
  train_dat <- filter(dat, phenotype_cc == "Control")
  apply_dat <- filter(dat, phenotype_cc == "Case")

  if (nrow(train_dat) == 0) stop("No Control rows found. Check phenotype labels or regex.")
  if (nrow(apply_dat) == 0) stop("No Case rows found. Check phenotype labels or regex.")

  message("TRAIN (Control) n = ", nrow(train_dat),
          " | APPLY (Case) n = ", nrow(apply_dat))

  X_train <- as.matrix(train_dat[feature_cols])
  X_apply <- as.matrix(apply_dat[feature_cols])
  bat_tr  <- train_dat$study
  bat_ap  <- apply_dat$study
  cov_tr  <- train_dat[, c("interview_age", "sex"), drop = FALSE]
  cov_ap  <- apply_dat[, c("interview_age", "sex"), drop = FALSE]

  # Warn about batches in APPLY not seen in TRAIN
  unseen_batches <- setdiff(levels(droplevels(bat_ap)), levels(droplevels(bat_tr)))
  if (length(unseen_batches) > 0) {
    message("⚠ Batches in APPLY not seen in TRAIN: ",
            paste(unseen_batches, collapse = ", "))
  }

  # Drop zero-variance covariates in TRAIN
  cov_keep <- names(which(vapply(
    cov_tr,
    function(v) var(suppressWarnings(as.numeric(v)), na.rm = TRUE) > 0,
    logical(1)
  )))
  if (!setequal(names(cov_tr), cov_keep)) {
    message("⚠ Dropping zero-variance covariate(s) in TRAIN: ",
            paste(setdiff(names(cov_tr), cov_keep), collapse = ", "))
    cov_tr <- cov_tr[, cov_keep, drop = FALSE]
    cov_ap <- cov_ap[, cov_keep, drop = FALSE]
  }
  if (ncol(cov_tr) == 0) stop("All covariates are constant in TRAIN.")

  # Drop features with NA/Inf remaining in TRAIN
  bad_na <- colnames(X_train)[!stats::complete.cases(t(X_train))]
  if (length(bad_na) > 0) {
    message("⚠ Dropping ", length(bad_na),
            " feature(s) with NA/Inf in TRAIN after imputation.")
    keep    <- setdiff(colnames(X_train), bad_na)
    X_train <- X_train[, keep, drop = FALSE]
    X_apply <- X_apply[, keep, drop = FALSE]
    feature_cols <- keep
  }

  # Drop features with zero within-batch variance in TRAIN
  bad_within <- c()
  for (lev in levels(droplevels(bat_tr))) {
    sub <- X_train[bat_tr == lev, , drop = FALSE]
    if (nrow(sub) < 2) stop("Batch '", lev, "' has < 2 rows in TRAIN.")
    v <- apply(sub, 2, function(v) var(v, na.rm = TRUE))
    bad_within <- union(bad_within, names(v)[v == 0 | is.na(v)])
  }
  if (length(bad_within) > 0) {
    message("⚠ Dropping ", length(bad_within),
            " feature(s) with zero within-batch variance in TRAIN.")
    keep    <- setdiff(colnames(X_train), bad_within)
    X_train <- X_train[, keep, drop = FALSE]
    X_apply <- X_apply[, keep, drop = FALSE]
    feature_cols <- keep
  }

  if (ncol(X_train) == 0) stop("No features left after pre-flight checks for TRAIN.")

  # ---------------------------------------------------------------------------
  # 10) Fit ComBat-GAM on Control, apply to Case
  # ---------------------------------------------------------------------------
  form <- as.formula(
    paste0("y ~ s(interview_age, k = 5) + ",
           paste(names(cov_tr)[names(cov_tr) != "interview_age"], collapse = " + "))
  )

  message("Fitting ComBat-GAM on ", nrow(X_train), " Control rows and ",
          ncol(X_train), " feature(s)...")

  fit <- comfam(
    data    = X_train,
    bat     = bat_tr,
    covar   = cov_tr,
    model   = mgcv::gam,
    formula = form,
    eb      = TRUE,
    std.var = TRUE
  )

  harm_tr <- if (!is.null(fit$dat.combat)) fit$dat.combat else fit$dat.covbat

  message("Applying ComBat-GAM to ", nrow(X_apply), " Case rows...")

  ap_pred <- predict(fit, newdata = X_apply, newbat = bat_ap, newcovar = cov_ap)
  harm_ap <- if (inherits(ap_pred, "comfam")) {
    if (!is.null(ap_pred$dat.combat)) ap_pred$dat.combat else ap_pred$dat.covbat
  } else if (is.matrix(ap_pred) || is.data.frame(ap_pred)) {
    as.matrix(ap_pred)
  } else {
    stop("Unexpected predict() return class: ", paste(class(ap_pred), collapse = ", "))
  }

  # Safety check: row counts must match before writing back
  if (nrow(harm_tr) != nrow(train_dat)) {
    stop("Row count mismatch: ComBat output has ", nrow(harm_tr),
         " rows but TRAIN has ", nrow(train_dat), " rows.")
  }
  if (nrow(harm_ap) != nrow(apply_dat)) {
    stop("Row count mismatch: ComBat output has ", nrow(harm_ap),
         " rows but APPLY has ", nrow(apply_dat), " rows.")
  }

  train_dat[feature_cols] <- harm_tr
  apply_dat[feature_cols] <- harm_ap

  # ---------------------------------------------------------------------------
  # 11) Reassemble and write output
  # ---------------------------------------------------------------------------
  out <- bind_rows(train_dat, apply_dat)

  output_meta_cols <- unique(c(
    "mr_id", "study", "src_subject_id", "subjectkey",
    "ndar_subject01_phenotype", #"phenotype_cc",
    "interview_age", "sex",
    clinical_col
  ))

  out_cols <- c(intersect(output_meta_cols, names(out)), feature_cols)
  write_csv(out[, out_cols], out_path)

  cat("✅ Saved ComBat-GAM harmonized file to:", out_path, "\n")
  cat("   Final rows:", nrow(out),
      "(Control:", nrow(train_dat), "| Case:", nrow(apply_dat), ")\n")
  cat("   Harmonized features:", length(feature_cols), "\n")
}

# -----------------------------------------------------------------------------
# Command-line arguments
# -----------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 4) {
  stop(
    "Usage: Rscript combat-gam.R <input.csv> <output.csv> <clinical.csv> <clinical_column>\n",
    "Example: Rscript combat-gam.R idps.csv idps_combat.csv clinical.csv hamd_hamd_total"
  )
}

in_path       <- args[1]
out_path      <- args[2]
clinical_path <- args[3]
clinical_col  <- args[4]

if (!nzchar(clinical_col)) stop("<clinical_column> cannot be empty.")

run_combat_gam(in_path, out_path, clinical_path, clinical_col)
