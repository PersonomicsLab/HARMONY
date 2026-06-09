#!/bin/bash
  
# === Load necessary module ===
module load workbench

# === Define Glasser atlas and output directory ===
HCP2016FS_ATLAS="/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/data/atlas/HCP-MMP1.0/210V_MPM_with_Atlas_ROIs2.32k_fs_LR.dlabel.nii"
OUT_DIR="/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/output/4_pre_idp/rfmri_HCP2016FS"
DATASETS=("ANXPE" "BANDA" "MDD" "STACT")

# === Loop over datasets ===
for dataset in "${DATASETS[@]}"; do
    echo "=============== Processing dataset: $dataset ==============="
    dataset_root="/ceph/intradb/archive/CinaB/CCF_${dataset}_STG"

    for subject_dir in "${dataset_root}"/*; do
        subject=$(basename "$subject_dir")
        echo "------- Subject: $subject ------"

        func="${subject_dir}/MNINonLinear/Results/rfMRI_REST/rfMRI_REST_Atlas_MSMAll_hp0_clean_rclean_tclean.dtseries.nii"

        if [[ -f "$func" ]]; then
            func_filename=$(basename "$func")
            func_run="${func_filename%%_Atlas_MSMAll_hp0_clean_rclean_tclean.dtseries.nii}"

            out_subj_dir="${OUT_DIR}/CCF_${dataset}_STG"
            mkdir -p "$out_subj_dir"

            # === Define output file paths ===
            out_ts_cifti="${out_subj_dir}/${subject}_${func_run}_HCP2016FS.ptseries.nii"
            out_ts_txt="${out_subj_dir}/${subject}_${func_run}_HCP2016FS_ts.txt"

            # === Run workbench commands ===
            echo "Extracting HCP2016FS timeseries for $subject ..."
            # === Extract timeseries based on HCP2016FS atlas ===
            wb_command -cifti-parcellate "$func" "$HCP2016FS_ATLAS" COLUMN "$out_ts_cifti"

            # === Convert to text ===
            wb_command -cifti-convert -to-text "$out_ts_cifti" "$out_ts_txt"

        else
            echo "❌ Skipped: $func not found for $subject"
        fi
    done
done
