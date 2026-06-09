#!/bin/bash
set -euo pipefail

# ====== FSL env ======
module load fsl
[[ -n "${FSLDIR:-}" && -f "$FSLDIR/etc/fslconf/fsl.sh" ]] && source "$FSLDIR/etc/fslconf/fsl.sh"
export FSLOUTPUTTYPE=NIFTI_GZ

# ====== CONFIG ======
thresh=1500
out_dir="/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/output/3_img/diffusion"
KEEP_TEMP=0   # set to 1 to keep temp dirs for debugging

# ====== ARGS ======
if [[ $# -lt 1 ]]; then
  echo "Usage: $0 /path/to/dataset_root"
  exit 1
fi
dataset="$1"
dataset_name=$(basename "$dataset")

# ====== OUTPUT ROOTS ======
tmp_root="$out_dir/$dataset_name/temp"
dti_root="$out_dir/$dataset_name/dti"
filt_root="$out_dir/$dataset_name/filtered"
tbss_root="$out_dir/$dataset_name/tbss"
mkdir -p "$tmp_root" "$dti_root" "$filt_root" "$tbss_root"

echo "=============== Running $dataset_name ==============="

shopt -s nullglob
for subj in "$dataset"/*; do
  [[ -d "$subj" ]] || continue
  subj_id=$(basename "$subj")
  input_dir="$subj/T1w/Diffusion"

  img="$input_dir/data.nii.gz"
  mask="$input_dir/nodif_brain_mask.nii.gz"
  bvecs="$input_dir/bvecs"
  bvals="$input_dir/bvals"

  # Write ALL filtered outputs OUTSIDE the archive (read-only input!)
  filt_dir="$filt_root/$subj_id"
  mkdir -p "$filt_dir"
  img_filt="$filt_dir/data_b${thresh}.nii.gz"
  bvecs_filt="$filt_dir/bvecs_b${thresh}"
  bvals_filt="$filt_dir/bvals_b${thresh}"

  out_prefix="$dti_root/$subj_id/dti"
  fa_output="${out_prefix}_FA.nii.gz"

  # ---------- sanity checks ----------
  if [[ ! -f "$img" || ! -f "$mask" || ! -f "$bvecs" || ! -f "$bvals" ]]; then
    echo "⚠️  Skipping $subj_id: missing required files"
    continue
  fi

  echo "→ Filtering volumes with bval > $thresh for $subj_id (keeping <= $thresh)"

  # Build list of 1-based columns to KEEP (<= thresh)
  flat_bvals="$(tr '\n' ' ' < "$bvals")"
  keep_cols="$(printf '%s\n' "$flat_bvals" | awk -v thr="$thresh" '
    {
      c=0;
      for (i=1; i<=NF; i++) {
        val=$i+0;
        if (val <= thr) { printf (c++ ? " " : ""); printf i; }
      }
      print "";
    }')"

  if [[ -z "$keep_cols" ]]; then
    echo "⚠️  All volumes exceed threshold ($thresh). Skipping $subj_id."
    continue
  fi

  IFS=' ' read -r -a keep_1based <<< "$keep_cols"
  keep_0based=()
  for c in "${keep_1based[@]}"; do keep_0based+=($((c-1))); done

  # Subject-specific temp dir with fixed suffix (_filt), no XXXX
  tmpdir="$tmp_root/${subj_id}_filt"
  rm -rf "$tmpdir"
  mkdir -p "$tmpdir"

  # If already have filtered outputs, reuse
  if [[ ! -f "$img_filt" || ! -f "$bvecs_filt" || ! -f "$bvals_filt" ]]; then
    # Split input 4D into 3D vols in temp
    fslsplit "$img" "$tmpdir/vol" -t

    # Collect files to keep in order (accept .nii.gz or .nii)
    keep_files=()
    for idx in "${keep_0based[@]}"; do
      fbase=$(printf "%s/vol%04d" "$tmpdir" "$idx")
      if   [[ -f "${fbase}.nii.gz" ]]; then keep_files+=("${fbase}.nii.gz")
      elif [[ -f "${fbase}.nii"    ]]; then keep_files+=("${fbase}.nii")
      else
        echo "⚠️  Expected split file missing: ${fbase}.nii[.gz]"
      fi
    done

    if [[ ${#keep_files[@]} -lt 7 ]]; then
      echo "⚠️  Only ${#keep_files[@]} kept volumes (too few for DTI). Skipping $subj_id."
      [[ "$KEEP_TEMP" -eq 1 ]] || rm -rf "$tmpdir"
      continue
    fi

    # Merge back to 4D filtered image (outside archive)
    fslmerge -t "$img_filt" "${keep_files[@]}"

    # Subset bvals/bvecs to match kept volumes (outside archive)
    awk -v idxs="$keep_cols" '
      BEGIN{ n=split(idxs, a, " "); }
      {
        for (i=1; i<=n; i++){ printf("%s%s", (i>1?" ":""), $a[i]); }
        printf("\n");
      }' "$bvals" > "$bvals_filt"

    awk -v idxs="$keep_cols" '
      BEGIN{ n=split(idxs, a, " "); }
      {
        for (i=1; i<=n; i++){ printf("%s%s", (i>1?" ":""), $a[i]); }
        printf("\n");
      }' "$bvecs" > "$bvecs_filt"
  else
    echo "✓ Using existing filtered files for $subj_id"
  fi

  # Clean temp dir (or keep for debugging)
  [[ "$KEEP_TEMP" -eq 1 ]] || rm -rf "$tmpdir"

  # ---------- Run dtifit on filtered series ----------
  if [[ -f "$fa_output" ]]; then
    echo "✓ Skipping $subj_id: dtifit already completed"
    continue
  fi

  echo "→ Running dtifit (b ≤ $thresh) for $subj_id..."
  mkdir -p "$(dirname "$out_prefix")"

  dtifit -k "$img_filt" \
         -m "$mask" \
         -r "$bvecs_filt" \
         -b "$bvals_filt" \
         -o "$out_prefix" \
         --wls --save_tensor
done
shopt -u nullglob

# ====== TBSS ======
echo "Running TBSS for $dataset_name..."
tbss_dir="$tbss_root/FA_tbss"
mkdir -p "$tbss_dir" "$tbss_dir/MD"

# Copy FA and MD images
had_fa=0
for subj_dir in "$dti_root"/*; do
  [[ -d "$subj_dir" ]] || continue
  fa="$subj_dir/dti_FA.nii.gz"
  md="$subj_dir/dti_MD.nii.gz"
  subj_id=$(basename "$subj_dir")
  if [[ -f "$fa" ]]; then cp "$fa" "$tbss_dir/${subj_id}.nii.gz"; had_fa=1; fi
  [[ -f "$md" ]] && cp "$md" "$tbss_dir/MD/${subj_id}.nii.gz"
done

if [[ "$had_fa" -eq 1 ]]; then
  cd "$tbss_dir"
  tbss_1_preproc *.nii.gz
  tbss_2_reg -T
  tbss_3_postreg -S
  tbss_4_prestats 0.2
  echo "✓ TBSS (FA) completed for $dataset_name"
else
  echo "No FA maps found; skipping TBSS."
fi
