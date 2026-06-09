#!/usr/bin/env bash
set -euo pipefail

# ============================================================
# Paths
# ============================================================

work_dir="/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/output"
input_dir="${work_dir}/4_pre_idp/rfmri_regularization"
output_dir="${work_dir}/5_idp/unharmonized"

mkdir -p "$output_dir"


# ============================================================
# Copy files without renaming
# ============================================================

cp "${input_dir}/amp_HCP2016FS.csv" \
   "${output_dir}/amp_HCP2016FS.csv"

cp "${input_dir}/amp_ICA200.csv" \
   "${output_dir}/amp_ICA200.csv"

cp "${input_dir}/amp_ICA25.csv" \
   "${output_dir}/amp_ICA25.csv"

cp "${input_dir}/full_corr_HCP2016FS.csv" \
   "${output_dir}/full_corr_HCP2016FS.csv"

cp "${input_dir}/full_corr_ICA200.csv" \
   "${output_dir}/full_corr_ICA200.csv"

cp "${input_dir}/full_corr_ICA25.csv" \
   "${output_dir}/full_corr_ICA25.csv"

cp "${input_dir}/bilat_full_corr_HCP2016FS.csv" \
   "${output_dir}/bilat_full_corr_HCP2016FS.csv"


# ============================================================
# Copy files and rename
# ============================================================

cp "${input_dir}/partial_corr_HCP2016FS_lambda2.csv" \
   "${output_dir}/partial_corr_HCP2016FS.csv"

cp "${input_dir}/partial_corr_ICA200_lambda1.csv" \
   "${output_dir}/partial_corr_ICA200.csv"

cp "${input_dir}/partial_corr_ICA25_lambda0p01.csv" \
   "${output_dir}/partial_corr_ICA25.csv"

cp "${input_dir}/bilat_partial_corr_HCP2016FS_lambda0p5.csv" \
   "${output_dir}/bilat_partial_corr_HCP2016FS.csv"


echo "Selected rfMRI IDP files copied to:"
echo "$output_dir"
