#!/usr/bin/env bash
set -euo pipefail

dataset="$1"
ica_dim="$2"

work_dir="/ceph/chpc/shared/janine_bijsterbosch_group/Harmony"

VENV="$work_dir/scripts/utils/harmony_py"
PY="$VENV/bin/python"

OUT_DIR="$work_dir/output/4_pre_idp/rfmri_dual_regression/ica${ica_dim}/CCF_${dataset}_STG"

GRP_MAP="$work_dir/data/atlas/HCP_groupICA/groupICA_3T_HCP1200_MSMAll_d${ica_dim}.ica/melodic_IC.dscalar.nii"

dataset_root="/ceph/intradb/archive/CinaB/CCF_${dataset}_STG"

SCRIPT="$work_dir/scripts/idp_extraction/run_dual_regression.py"

mkdir -p "$OUT_DIR"

# ------------------------------------------------------------
# Check inputs
# ------------------------------------------------------------
if [[ ! -f "$GRP_MAP" ]]; then
    echo "ERROR: group map not found:"
    echo "$GRP_MAP"
    exit 1
fi

if [[ ! -f "$SCRIPT" ]]; then
    echo "ERROR: Python script not found:"
    echo "$SCRIPT"
    exit 1
fi

if [[ ! -d "$dataset_root" ]]; then
    echo "ERROR: dataset root not found:"
    echo "$dataset_root"
    exit 1
fi

# ------------------------------------------------------------
# Run per subject
# ------------------------------------------------------------
for subject_dir in "$dataset_root"/*; do
    [[ -d "$subject_dir" ]] || continue

    subject=$(basename "$subject_dir")

    func="$subject_dir/MNINonLinear/Results/rfMRI_REST/rfMRI_REST_Atlas_MSMAll_hp0_clean_rclean_tclean.dtseries.nii"

    if [[ ! -f "$func" ]]; then
        echo "Skipped: $subject | missing func"
        continue
    fi

    out_map="$OUT_DIR/${subject}_surf.dscalar.nii"
    out_ts="$OUT_DIR/${subject}_ts.csv"
    out_amp="$OUT_DIR/${subject}_amp.csv"
    out_spectra="$OUT_DIR/${subject}_spectra.csv"

    if [[ -f "$out_map" && -f "$out_ts" ]]; then
        echo "Already done: $subject"
        continue
    fi

    echo "Running: $subject"

    "$PY" "$SCRIPT" \
        -func "$func" \
        -map "$out_map" \
        -timecourse "$out_ts" \
        -grp_map "$GRP_MAP" \
        --amplitude "$out_amp" \
        --spectra "$out_spectra"

done

echo "All done for dataset=$dataset, ICA dim=$ica_dim"
