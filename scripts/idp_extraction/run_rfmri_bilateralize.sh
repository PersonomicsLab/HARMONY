#!/usr/bin/env bash
set -euo pipefail

# === Load Python ===
module load python
source /ceph/chpc/shared/janine_bijsterbosch_group/Harmony/scripts/utils/harmony_py/bin/activate

# === Define root input/output path ===
IN_ROOT="/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/output/4_pre_idp/rfmri_HCP2016FS"

# === Loop over all dataset folders ===
for dataset_dir in "$IN_ROOT"/CCF_*_STG; do

    # Skip if no dataset folders exist
    [[ -d "$dataset_dir" ]] || continue

    dataset_name=$(basename "$dataset_dir")

    echo "========================================"
    echo "Processing dataset: $dataset_name"
    echo "Input/output dir: $dataset_dir"
    echo "========================================"

    # === Loop over each HCP2016FS ts file in dataset ===
    shopt -s nullglob
    files=("$dataset_dir"/*_HCP2016FS_ts.txt)
    shopt -u nullglob

    if [[ ${#files[@]} -eq 0 ]]; then
        echo "No *_HCP2016FS_ts.txt files found in $dataset_dir"
        continue
    fi

    for file in "${files[@]}"; do
        filename=$(basename "$file")

        subject_base="${filename%_HCP2016FS_ts.txt}"
        out_file="${dataset_dir}/${subject_base}_HCP2016FS_ts_bilat.txt"

        echo "Processing: $filename"
        echo "Output:     $(basename "$out_file")"

        python3 - <<EOF
import numpy as np

in_file = "$file"
out_file = "$out_file"

# Load timeseries
ts_raw = np.loadtxt(in_file)

# Keep track of original orientation.
# Your current input appears to be:
# rows = regions, columns = timepoints
if ts_raw.shape[0] == 379:
    original_orientation = "regions_by_timepoints"
    ts = ts_raw.T  # convert to timepoints x regions for processing

elif ts_raw.shape[1] == 379:
    original_orientation = "timepoints_by_regions"
    ts = ts_raw

else:
    raise ValueError(
        f"{in_file}: Expected one dimension to be 379 regions, got shape {ts_raw.shape}"
    )

print(f"Original input shape: {ts_raw.shape}")
print(f"Processing shape: {ts.shape}")

# Now ts is timepoints x 379 regions
# Assumption:
# columns 0-179   = left cortical parcels
# columns 180-359 = right cortical parcels
# columns 360-378 = FS/subcortical regions

# === Bilateralize cortical Glasser parcels ===
left_cortex = ts[:, 0:180]
right_cortex = ts[:, 180:360]
cortex_bilat = (left_cortex + right_cortex) / 2.0

# === Bilateralize subcortical regions ===
# Average subcortical regions:
# left:  360, 361, 362, 363, 364, 366, 367, 368, 369
# right: 370-378
# Brainstem/midline: 365, kept separately
sub_L = ts[:, [360, 361, 362, 363, 364, 366, 367, 368, 369]]
sub_R = ts[:, 370:379]
sub_bilat = (sub_L + sub_R) / 2.0

# Isolated brainstem column 365, 0-based indexing
sub_mid = ts[:, [365]]

# Final bilateralized matrix:
# 180 cortical bilateral parcels + 9 subcortical bilateral regions + 1 brainstem = 190 regions
ts_bilat = np.concatenate([cortex_bilat, sub_bilat, sub_mid], axis=1)

if ts_bilat.shape[1] != 190:
    raise ValueError(
        f"Expected 190 regions after bilateralization, got shape {ts_bilat.shape}"
    )

# Save in the same orientation as the original input
if original_orientation == "regions_by_timepoints":
    ts_bilat_out = ts_bilat.T  # 190 x timepoints
else:
    ts_bilat_out = ts_bilat    # timepoints x 190

np.savetxt(out_file, ts_bilat_out, fmt="%.8f")

print(f"Saved: {out_file}")
print(f"Output shape: {ts_bilat_out.shape}")
EOF

    done
done

echo "Done."
