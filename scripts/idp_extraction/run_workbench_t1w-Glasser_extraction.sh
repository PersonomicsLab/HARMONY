#!/usr/bin/env bash
set -euo pipefail

# ============================================================
# HCP-MMP1.0 / Glasser 360 cortical structural IDP extraction
#
# Final outputs:
#   cortical_volume_HCP-MMP.csv
#   cortical_thickness_HCP-MMP.csv
#   cortical_myelin_HCP-MMP.csv
#
# Intermediate outputs:
#   /ceph/chpc/shared/janine_bijsterbosch_group/Harmony/output/4_pre_idp/smri_HCP-MMP1.0/
#
# Required:
#   - wb_command available
#   - python with pandas
#   - HCP-MMP1.0 32k fs_LR dlabel atlas
# ============================================================


# ------------------------------------------------------------
# Modules
# ------------------------------------------------------------

module load workbench || true
module load python/3.10.9 || true

if ! command -v wb_command >/dev/null 2>&1; then
    echo "[ERROR] wb_command not found in PATH."
    echo "Please load the correct Workbench module before running."
    exit 1
fi


# ------------------------------------------------------------
# Paths
# ------------------------------------------------------------

ARCHIVE_ROOT="/ceph/intradb/archive/CinaB"

WORK_DIR="/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/output/4_pre_idp/smri_HCP-MMP1.0"

FINAL_OUT="/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/output/5_idp/unharmonized"

# Edit this only if your HCP-MMP1.0 dlabel atlas lives elsewhere
HCP_MMP_DLABEL="/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/data/atlas/HCP-MMP1.0/Q1-Q6_RelatedValidation210.CorticalAreas_dil_Final_Final_Areas_Group_Colors.32k_fs_LR.dlabel.nii"
MANIFEST="${WORK_DIR}/HCP-MMP_subject_manifest.csv"
PARCEL_TABLE="${WORK_DIR}/HCP-MMP_parcel_label_table.txt"

TMP_DIR="${WORK_DIR}/tmp"
PSCALAR_DIR="${WORK_DIR}/pscalar"
TEXT_DIR="${WORK_DIR}/text"

mkdir -p "$WORK_DIR"
mkdir -p "$FINAL_OUT"
mkdir -p "$TMP_DIR"
mkdir -p "$PSCALAR_DIR"
mkdir -p "$TEXT_DIR"


# ------------------------------------------------------------
# Check atlas exists
# ------------------------------------------------------------

if [[ ! -f "$HCP_MMP_DLABEL" ]]; then
    echo "[ERROR] HCP-MMP1.0 dlabel atlas not found:"
    echo "        $HCP_MMP_DLABEL"
    echo ""
    echo "Edit HCP_MMP_DLABEL in this script to the correct atlas path."
    exit 1
fi


# ------------------------------------------------------------
# Dataset / study mapping
# ------------------------------------------------------------

datasets=(BANDA STACT ANXPE MDD)

declare -A STUDY_MAP
STUDY_MAP["BANDA"]="BANDA"
STUDY_MAP["STACT"]="DES"
STUDY_MAP["ANXPE"]="DAM"
STUDY_MAP["MDD"]="MDD"


# ------------------------------------------------------------
# Export HCP-MMP label table
# ------------------------------------------------------------

echo "Exporting HCP-MMP1.0 label table..."

wb_command -cifti-label-export-table \
    "$HCP_MMP_DLABEL" \
    1 \
    "$PARCEL_TABLE"


# ------------------------------------------------------------
# Create manifest header
# ------------------------------------------------------------

echo "mr_id,study,src_subject_id,dataset,fs32k_dir,has_thickness,has_myelin,has_surfaces,processed_thickness,processed_myelin,processed_volume" > "$MANIFEST"


# ------------------------------------------------------------
# Loop over datasets and subjects
# ------------------------------------------------------------

echo ""
echo "Starting HCP-MMP1.0 cortical structural extraction..."
echo ""

for dataset in "${datasets[@]}"; do

    study="${STUDY_MAP[$dataset]}"
    dataset_dir="${ARCHIVE_ROOT}/CCF_${dataset}_STG"

    echo "================================================================================"
    echo "Dataset: ${dataset} -> ${study}"
    echo "Directory: ${dataset_dir}"
    echo "================================================================================"

    if [[ ! -d "$dataset_dir" ]]; then
        echo "[WARNING] Dataset directory missing, skipping:"
        echo "          $dataset_dir"
        continue
    fi

    for subject_dir in "$dataset_dir"/*; do

        [[ -d "$subject_dir" ]] || continue

        mr_id="$(basename "$subject_dir")"
        src_subject_id="${mr_id/_MR/}"

        mni_dir="${subject_dir}/MNINonLinear"
        fs32k_dir="${mni_dir}/fsaverage_LR32k"

        thickness_file="${fs32k_dir}/${mr_id}.corrThickness_MSMAll.32k_fs_LR.dscalar.nii"
        myelin_file="${fs32k_dir}/${mr_id}.MyelinMap_BC_MSMAll.32k_fs_LR.dscalar.nii"

        L_white="${fs32k_dir}/${mr_id}.L.white_MSMAll.32k_fs_LR.surf.gii"
        R_white="${fs32k_dir}/${mr_id}.R.white_MSMAll.32k_fs_LR.surf.gii"

        L_pial="${fs32k_dir}/${mr_id}.L.pial_MSMAll.32k_fs_LR.surf.gii"
        R_pial="${fs32k_dir}/${mr_id}.R.pial_MSMAll.32k_fs_LR.surf.gii"

        L_mid="${fs32k_dir}/${mr_id}.L.midthickness_MSMAll.32k_fs_LR.surf.gii"
        R_mid="${fs32k_dir}/${mr_id}.R.midthickness_MSMAll.32k_fs_LR.surf.gii"

        has_thickness=0
        has_myelin=0
        has_surfaces=0

        processed_thickness=0
        processed_myelin=0
        processed_volume=0

        [[ -f "$thickness_file" ]] && has_thickness=1
        [[ -f "$myelin_file" ]] && has_myelin=1

        if [[ -f "$L_white" && -f "$R_white" && -f "$L_pial" && -f "$R_pial" ]]; then
            has_surfaces=1
        fi


        # ====================================================
        # 1. Thickness: HCP-MMP parcel mean
        #    Area-weighted using midthickness surfaces
        # ====================================================

        if [[ "$has_thickness" -eq 1 && -f "$L_mid" && -f "$R_mid" ]]; then

            thickness_pscalar="${PSCALAR_DIR}/${mr_id}.cortical_thickness_HCP-MMP.pscalar.nii"
            thickness_txt="${TEXT_DIR}/${mr_id}.cortical_thickness_HCP-MMP.txt"

	    wb_command -cifti-parcellate \
                "$thickness_file" \
                "$HCP_MMP_DLABEL" \
                COLUMN \
                "$thickness_pscalar" \
                -spatial-weights \
                -left-area-surf "$L_mid" \
                -right-area-surf "$R_mid" \
                -method MEAN

            wb_command -cifti-convert \
                -to-text \
                "$thickness_pscalar" \
                "$thickness_txt"

            processed_thickness=1

        else
            echo "[WARNING] Missing thickness input for ${mr_id}; skipping thickness."
        fi


        # ====================================================
        # 2. Myelin: HCP-MMP parcel mean
        #    Area-weighted using midthickness surfaces
        # ====================================================

        if [[ "$has_myelin" -eq 1 && -f "$L_mid" && -f "$R_mid" ]]; then

            myelin_pscalar="${PSCALAR_DIR}/${mr_id}.cortical_myelin_HCP-MMP.pscalar.nii"
            myelin_txt="${TEXT_DIR}/${mr_id}.cortical_myelin_HCP-MMP.txt"

	    wb_command -cifti-parcellate \
                "$myelin_file" \
                "$HCP_MMP_DLABEL" \
                COLUMN \
                "$myelin_pscalar" \
		-spatial-weights \
                -left-area-surf "$L_mid" \
                -right-area-surf "$R_mid" \
                -method MEAN 
            wb_command -cifti-convert \
                -to-text \
                "$myelin_pscalar" \
                "$myelin_txt"

            processed_myelin=1

        else
            echo "[WARNING] Missing myelin input for ${mr_id}; skipping myelin."
        fi


        # ====================================================
        # 3. Cortical volume:
        #    - Compute left/right per-vertex wedge volume
        #    - Create dense scalar using thickness CIFTI as template
        #    - Parcel-sum within HCP-MMP regions
        # ====================================================

        if [[ "$has_surfaces" -eq 1 && "$has_thickness" -eq 1 ]]; then

            L_wedge="${TMP_DIR}/${mr_id}.L.wedge_volume.shape.gii"
            R_wedge="${TMP_DIR}/${mr_id}.R.wedge_volume.shape.gii"

            volume_dscalar="${TMP_DIR}/${mr_id}.cortical_volume.32k_fs_LR.dscalar.nii"
            volume_pscalar="${PSCALAR_DIR}/${mr_id}.cortical_volume_HCP-MMP.pscalar.nii"
            volume_txt="${TEXT_DIR}/${mr_id}.cortical_volume_HCP-MMP.txt"

            wb_command -surface-wedge-volume \
                "$L_white" \
                "$L_pial" \
                "$L_wedge"

            wb_command -surface-wedge-volume \
                "$R_white" \
                "$R_pial" \
                "$R_wedge"

            wb_command -cifti-create-dense-from-template \
                "$thickness_file" \
                "$volume_dscalar" \
                -metric CORTEX_LEFT "$L_wedge" \
                -metric CORTEX_RIGHT "$R_wedge"

            wb_command -cifti-parcellate \
                "$volume_dscalar" \
                "$HCP_MMP_DLABEL" \
                COLUMN \
                "$volume_pscalar" \
                -method SUM

            wb_command -cifti-convert \
                -to-text \
                "$volume_pscalar" \
                "$volume_txt"

            processed_volume=1

        else
            echo "[WARNING] Missing volume input surfaces for ${mr_id}; skipping cortical volume."
        fi


        # ====================================================
        # Manifest row
        # ====================================================

        echo "${mr_id},${study},${src_subject_id},${dataset},${fs32k_dir},${has_thickness},${has_myelin},${has_surfaces},${processed_thickness},${processed_myelin},${processed_volume}" >> "$MANIFEST"

    done
done


# ------------------------------------------------------------
# Combine subject-level text outputs into final CSVs
# ------------------------------------------------------------

echo ""
echo "Combining parcel outputs into final CSV files..."

python <<'PY'
from pathlib import Path
import pandas as pd


# ============================================================
# Paths
# ============================================================

WORK_DIR = Path(
    "/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/output/4_pre_idp/smri_HCP-MMP1.0"
)

FINAL_OUT = Path(
    "/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/output/5_idp/unharmonized"
)

TEXT_DIR = WORK_DIR / "text"
MANIFEST = WORK_DIR / "HCP-MMP_subject_manifest.csv"
PARCEL_TABLE = WORK_DIR / "HCP-MMP_parcel_label_table.txt"


# ============================================================
# Read parcel names from exported HCP-MMP label table
# ============================================================

def read_parcel_names(parcel_table: Path) -> list[str]:
    """
    Workbench label-export table format is repeating blocks:
        label_name
        label_key R G B A

    We keep all non-unlabeled labels and preserve numeric-key order.
    """
    lines = [line.strip() for line in parcel_table.read_text().splitlines() if line.strip()]

    entries = []

    i = 0
    while i < len(lines) - 1:
        name = lines[i]
        numeric_line = lines[i + 1].split()

        try:
            key = int(numeric_line[0])
        except Exception:
            i += 1
            continue

        if key != 0:
            entries.append((key, name))

        i += 2

    entries = sorted(entries, key=lambda x: x[0])
    parcel_names = [name for _, name in entries]

    return parcel_names


parcel_names = read_parcel_names(PARCEL_TABLE)

if len(parcel_names) != 360:
    print(
        f"[WARNING] Expected 360 HCP-MMP parcels, but found {len(parcel_names)} "
        "in the exported label table."
    )


# ============================================================
# Load manifest
# ============================================================

manifest = pd.read_csv(MANIFEST)


# ============================================================
# Read one subject text vector
# ============================================================

def read_vector(txt_path: Path) -> list[float]:
    """
    wb_command -cifti-convert -to-text writes text values.
    Flatten all numeric values into a single parcel vector.
    """
    vals = []

    with open(txt_path, "r") as f:
        for line in f:
            parts = line.strip().split()
            for p in parts:
                vals.append(float(p))

    return vals


# ============================================================
# Build final metric table
# ============================================================

def build_metric_table(
    metric_name: str,
    processed_col: str,
    out_filename: str,
) -> None:

    rows = []

    included_manifest = manifest.loc[manifest[processed_col] == 1].copy()

    for _, row in included_manifest.iterrows():

        mr_id = row["mr_id"]
        txt_path = TEXT_DIR / f"{mr_id}.{metric_name}_HCP-MMP.txt"

        if not txt_path.exists():
            print(f"[WARNING] Missing text file, skipping: {txt_path}")
            continue

        values = read_vector(txt_path)

        if len(values) != len(parcel_names):
            print(
                f"[WARNING] Parcel count mismatch for {mr_id} {metric_name}: "
                f"{len(values)} values vs {len(parcel_names)} parcel names. Skipping."
            )
            continue

        out_row = {
            "mr_id": row["mr_id"],
            "study": row["study"],
            "src_subject_id": row["src_subject_id"],
        }

        out_row.update(dict(zip(parcel_names, values)))
        rows.append(out_row)

    df = pd.DataFrame(rows)

    ordered_cols = ["mr_id", "study", "src_subject_id"] + parcel_names
    df = df.reindex(columns=ordered_cols)

    out_path = FINAL_OUT / out_filename
    df.to_csv(out_path, index=False)

    print(f"Saved: {out_path}")
    print(f"Shape: {df.shape}")


# ============================================================
# Final tables
# ============================================================

build_metric_table(
    metric_name="cortical_volume",
    processed_col="processed_volume",
    out_filename="cortical_volume_HCP-MMP.csv",
)

build_metric_table(
    metric_name="cortical_thickness",
    processed_col="processed_thickness",
    out_filename="cortical_thickness_HCP-MMP.csv",
)

build_metric_table(
    metric_name="cortical_myelin",
    processed_col="processed_myelin",
    out_filename="cortical_myelin_HCP-MMP.csv",
)

PY


# ------------------------------------------------------------
# Done
# ------------------------------------------------------------

echo ""
echo "Done."
echo "Final outputs written to:"
echo "$FINAL_OUT"
echo ""
echo "Expected files:"
echo "  cortical_volume_HCP-MMP.csv"
echo "  cortical_thickness_HCP-MMP.csv"
echo "  cortical_myelin_HCP-MMP.csv"
echo ""
echo "Intermediate manifest:"
echo "  $MANIFEST"
