#!/usr/bin/env bash
set -euo pipefail

OUT_CSV="/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/data/pipeline_count.csv"

# Studies to scan
STUDIES=(BANDA STACT ANXPE MDD)

# --- helper: return 1 if any of the given paths exists, else 0
has_any() {
  for pattern in "$@"; do
    if compgen -G "$pattern" > /dev/null; then
      echo 1
      return
    fi
  done
  echo 0
}

# map folder study name -> desired label in CSV
map_study_label() {
  local s="$1"
  case "$s" in
    STACT) echo "DES" ;;
    ANXPE) echo "DAM" ;;
    BANDA) echo "BANDA" ;;
    MDD)   echo "MDD" ;;
    *)     echo "$s" ;;
  esac
}

mkdir -p "$(dirname "$OUT_CSV")"
echo "study,mr_id,All,Raw_T1w,PreFreeSurfer,FreeSurfer,PostFreesurfer,Myelin,Raw_rfMRI,fMRIVolume,fMRISurface,ICAFix,MSMAll,Rclean,Tclean,Raw_DWI,PreEddy,Eddy,PostEddy" > "$OUT_CSV"

shopt -s nullglob
for study in "${STUDIES[@]}"; do
  ROOT_GLOB="/ceph/intradb/archive/CinaB/CCF_${study}_STG/*"
  study_label="$(map_study_label "$study")"

  for mr_path in $ROOT_GLOB; do
    [[ -d "$mr_path" ]] || continue
    mr_id="$(basename "$mr_path")"
    folder_flag=1

    #structural
    raw_t1w_flag="$(has_any \
      "$mr_path/unprocessed/T1w*/*T1w*.nii.gz" \
      "$mr_path/unprocessed/*T1w*.nii.gz" \
    )"
    prefreesurfer_flag="$(has_any \
      "$mr_path/T1w/T1w_acpc_dc.nii.gz" \
    )"
    freesurfer_flag="$(has_any \
      "$mr_path/T1w/${mr_id}/mri/aparc+aseg.mgz" \
    )"
    postfreesurfer_flag="$(has_any \
      "$mr_path/MNINonLinear/${mr_id}.thickness.164k_fs_LR.dscalar.nii" \
    )"
    myelin_flag="$(has_any \
      "$mr_path/MNINonLinear/${mr_id}.MyelinMap_BC.164k_fs_LR.dscalar.nii" \
      "$mr_path/MNINonLinear/${mr_id}.MyelinMap_BC_MSMAll.164k_fs_LR.dscalar.nii" \
    )"

    #functional
    raw_rfmri_flag="$(has_any \
      "$mr_path/unprocessed/rfMRI_REST*/*rfMRI_REST*.nii.gz" \
      "$mr_path/unprocessed/rfMRI*/*rfMRI*.nii.gz" \
    )"
    fmrivolume_flag="$(has_any \
      "$mr_path/MNINonLinear/Results/fMRI_CONCAT_ALL/fMRI_CONCAT_ALL_hp0.nii.gz" \
    )"
    fmrisurface_flag="$(has_any \
      "$mr_path/MNINonLinear/Results/fMRI_CONCAT_ALL/fMRI_CONCAT_ALL_Atlas.dtseries.nii" \
    )"
    icafix_flag="$(has_any \
      "$mr_path/MNINonLinear/Results/rfMRI_REST/rfMRI_REST_Atlas_hp0_clean.dtseries.nii" \
    )"
    msmall_flag="$(has_any \
      "$mr_path/MNINonLinear/Results/rfMRI_REST/rfMRI_REST_Atlas_MSMAll_hp0_clean.dtseries.nii" \
    )"
    rclean_flag="$(has_any \
      "$mr_path/MNINonLinear/Results/fMRI_CONCAT_ALL/fMRI_CONCAT_ALL_Atlas_hp0_clean_rclean.dtseries.nii" \
    )"
    tclean_flag="$(has_any \
      "$mr_path/MNINonLinear/Results/rfMRI_REST/rfMRI_REST_Atlas_MSMAll_hp0_clean_rclean_tclean.dtseries.nii" \
    )"

    #diffusion
    raw_dwi_flag="$(has_any \
      "$mr_path/unprocessed/Diffusion/*/*dMRI*.nii.gz" \
      "$mr_path/unprocessed/Diffusion/*dMRI*.nii.gz" \
    )"
    preeddy_flag="$(has_any \
      "$mr_path/Diffusion/topup/*fieldcoef*.nii.gz" \
      "$mr_path/Diffusion/topup/*movpar*.txt" \
    )"  
    eddy_flag="$(has_any \
      "$mr_path/Diffusion/eddy/eddy_unwarped_images.nii.gz" \
    )"
    posteddy_flag="$(has_any \
      "$mr_path/Diffusion/data/data.nii.gz" \
    )"

    echo "${study_label},${mr_id},${folder_flag},${raw_t1w_flag},${prefreesurfer_flag},${freesurfer_flag},${postfreesurfer_flag},${myelin_flag},${raw_rfmri_flag},${fmrivolume_flag},${fmrisurface_flag},${icafix_flag},${msmall_flag},${rclean_flag},${tclean_flag},${raw_dwi_flag},${preeddy_flag},${eddy_flag},${posteddy_flag}" >> "$OUT_CSV"
  done
done

echo "Wrote: $OUT_CSV"

