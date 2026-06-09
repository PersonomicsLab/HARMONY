#!/usr/bin/env bash
set -euo pipefail

# ============================================================
# FreeSurfer structural IDP extraction
#
# Final outputs:
#   cortical_volume_DKT.csv
#   cortical_thickness_DKT.csv
#   subcortical_volume_FS.csv
#
# Intermediate outputs:
#   output/4_pre_idp/smri_freesurfer/
# ============================================================


# ------------------------------------------------------------
# Modules
# ------------------------------------------------------------

module load freesurfer/7.4.1
module load python/3.10.9


# ------------------------------------------------------------
# Paths
# ------------------------------------------------------------

ARCHIVE_ROOT="/ceph/intradb/archive/CinaB"

WORK_DIR="/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/output/4_pre_idp/smri_freesurfer"

FINAL_OUT="/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/output/5_idp/unharmonized"

LINKS_DIR="${WORK_DIR}/subjects_links"
TABLE_DIR="${WORK_DIR}/tables"

MANIFEST="${WORK_DIR}/freesurfer_subject_manifest.csv"
DKT_SUBJECTS="${WORK_DIR}/subjects_with_DKT.txt"
ASEG_SUBJECTS="${WORK_DIR}/subjects_with_ASEG.txt"


# ------------------------------------------------------------
# Make folders
# ------------------------------------------------------------

mkdir -p "$WORK_DIR"
mkdir -p "$FINAL_OUT"
mkdir -p "$TABLE_DIR"

rm -rf "$LINKS_DIR"
mkdir -p "$LINKS_DIR"

: > "$DKT_SUBJECTS"
: > "$ASEG_SUBJECTS"


# ------------------------------------------------------------
# Study mapping
# ------------------------------------------------------------

datasets=(BANDA STACT ANXPE MDD)

declare -A STUDY_MAP
STUDY_MAP["BANDA"]="BANDA"
STUDY_MAP["STACT"]="DES"
STUDY_MAP["ANXPE"]="DAM"
STUDY_MAP["MDD"]="MDD"


# ------------------------------------------------------------
# Build subject manifest and FreeSurfer symlink directory
# ------------------------------------------------------------

echo "fs_alias,dataset,study,mr_id,src_subject_id,fs_dir,has_lh_DKT,has_rh_DKT,has_ASEG,in_DKT_table,in_ASEG_table" > "$MANIFEST"

echo "Building FreeSurfer subject links and manifest..."

for dataset in "${datasets[@]}"; do

    study="${STUDY_MAP[$dataset]}"
    dataset_dir="${ARCHIVE_ROOT}/CCF_${dataset}_STG"

    echo ""
    echo "Dataset: ${dataset} -> ${study}"
    echo "Scanning: ${dataset_dir}"

    if [[ ! -d "$dataset_dir" ]]; then
        echo "[WARNING] Dataset directory not found, skipping: $dataset_dir"
        continue
    fi

    for subject_dir in "$dataset_dir"/*; do

        [[ -d "$subject_dir" ]] || continue

        mr_id="$(basename "$subject_dir")"
        src_subject_id="${mr_id/_MR/}"

        fs_dir="${subject_dir}/T1w/${mr_id}"

        lh_dkt_stats="${fs_dir}/stats/lh.aparc.DKTatlas.stats"
        rh_dkt_stats="${fs_dir}/stats/rh.aparc.DKTatlas.stats"
        aseg_stats="${fs_dir}/stats/aseg.stats"

        fs_alias="${dataset}__${mr_id}"

        has_lh_DKT=0
        has_rh_DKT=0
        has_ASEG=0
        in_DKT_table=0
        in_ASEG_table=0

        [[ -f "$lh_dkt_stats" ]] && has_lh_DKT=1
        [[ -f "$rh_dkt_stats" ]] && has_rh_DKT=1
        [[ -f "$aseg_stats" ]] && has_ASEG=1

        # Create symlink only when a FreeSurfer directory exists
        if [[ -d "$fs_dir" ]]; then
            ln -sfn "$fs_dir" "${LINKS_DIR}/${fs_alias}"
        fi

        # Include in DKT extraction only if both hemispheres exist
        if [[ "$has_lh_DKT" -eq 1 && "$has_rh_DKT" -eq 1 ]]; then
            echo "$fs_alias" >> "$DKT_SUBJECTS"
            in_DKT_table=1
        fi

        # Include in ASEG extraction if aseg.stats exists
        if [[ "$has_ASEG" -eq 1 ]]; then
            echo "$fs_alias" >> "$ASEG_SUBJECTS"
            in_ASEG_table=1
        fi

        echo "${fs_alias},${dataset},${study},${mr_id},${src_subject_id},${fs_dir},${has_lh_DKT},${has_rh_DKT},${has_ASEG},${in_DKT_table},${in_ASEG_table}" >> "$MANIFEST"

    done
done


# ------------------------------------------------------------
# Report counts
# ------------------------------------------------------------

n_dkt=$(wc -l < "$DKT_SUBJECTS")
n_aseg=$(wc -l < "$ASEG_SUBJECTS")

echo ""
echo "Subjects with complete bilateral DKT stats: $n_dkt"
echo "Subjects with ASEG stats:                  $n_aseg"
echo "Manifest saved to: $MANIFEST"


# ------------------------------------------------------------
# Set FreeSurfer SUBJECTS_DIR
# ------------------------------------------------------------

export SUBJECTS_DIR="$LINKS_DIR"

echo ""
echo "SUBJECTS_DIR=${SUBJECTS_DIR}"


# ------------------------------------------------------------
# Read subjects into bash arrays
# ------------------------------------------------------------

mapfile -t DKT_ARRAY < "$DKT_SUBJECTS"
mapfile -t ASEG_ARRAY < "$ASEG_SUBJECTS"


# ------------------------------------------------------------
# Extract cortical DKT volume
# ------------------------------------------------------------

echo ""
echo "Extracting cortical DKT volume tables..."

aparcstats2table \
    --subjects "${DKT_ARRAY[@]}" \
    --hemi lh \
    --meas volume \
    --parc aparc.DKTatlas \
    --delimiter comma \
    --tablefile "${TABLE_DIR}/lh_cortical_volume_DKT.csv"

aparcstats2table \
    --subjects "${DKT_ARRAY[@]}" \
    --hemi rh \
    --meas volume \
    --parc aparc.DKTatlas \
    --delimiter comma \
    --tablefile "${TABLE_DIR}/rh_cortical_volume_DKT.csv"


# ------------------------------------------------------------
# Extract cortical DKT thickness
# ------------------------------------------------------------

echo ""
echo "Extracting cortical DKT thickness tables..."

aparcstats2table \
    --subjects "${DKT_ARRAY[@]}" \
    --hemi lh \
    --meas thickness \
    --parc aparc.DKTatlas \
    --delimiter comma \
    --tablefile "${TABLE_DIR}/lh_cortical_thickness_DKT.csv"

aparcstats2table \
    --subjects "${DKT_ARRAY[@]}" \
    --hemi rh \
    --meas thickness \
    --parc aparc.DKTatlas \
    --delimiter comma \
    --tablefile "${TABLE_DIR}/rh_cortical_thickness_DKT.csv"


# ------------------------------------------------------------
# Extract subcortical ASEG volumes
# ------------------------------------------------------------

echo ""
echo "Extracting subcortical ASEG volume table..."

asegstats2table \
    --subjects "${ASEG_ARRAY[@]}" \
    --meas volume \
    --delimiter comma \
    --tablefile "${TABLE_DIR}/subcortical_volume_FS_raw.csv"


# ------------------------------------------------------------
# Merge, format, and save final CSVs
# ------------------------------------------------------------

echo ""
echo "Combining tables and writing final CSVs..."

python <<'PY'
from pathlib import Path
import pandas as pd


# ============================================================
# Paths
# ============================================================

WORK_DIR = Path(
    "/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/output/4_pre_idp/smri_freesurfer"
)

TABLE_DIR = WORK_DIR / "tables"

FINAL_OUT = Path(
    "/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/output/5_idp/unharmonized"
)

MANIFEST = WORK_DIR / "freesurfer_subject_manifest.csv"


# ============================================================
# Helper functions
# ============================================================

def read_fs_table(path: Path) -> pd.DataFrame:
    """
    Read a FreeSurfer output table and rename the first column to fs_alias.
    FreeSurfer writes the subject identifier in column 1.
    """
    df = pd.read_csv(path)
    first_col = df.columns[0]
    df = df.rename(columns={first_col: "fs_alias"})
    return df


def add_metadata(df: pd.DataFrame, manifest: pd.DataFrame) -> pd.DataFrame:
    """
    Add mr_id, study, src_subject_id and place them first.
    """
    meta = manifest[
        ["fs_alias", "mr_id", "study", "src_subject_id"]
    ].drop_duplicates()

    out = meta.merge(
        df,
        on="fs_alias",
        how="inner",
        validate="one_to_one"
    )

    out = out.drop(columns=["fs_alias"])

    first_cols = ["mr_id", "study", "src_subject_id"]
    remaining_cols = [c for c in out.columns if c not in first_cols]

    return out[first_cols + remaining_cols]


def merge_lh_rh(lh_path: Path, rh_path: Path) -> pd.DataFrame:
    """
    Merge left and right hemisphere FreeSurfer tables.

    If any non-subject columns appear in both hemispheres
    (e.g., repeated summary columns), keep the LH version once
    and drop the duplicated RH copy.
    """
    lh = read_fs_table(lh_path)
    rh = read_fs_table(rh_path)

    duplicate_nonkey_cols = [
        col for col in rh.columns
        if col in lh.columns and col != "fs_alias"
    ]

    if duplicate_nonkey_cols:
        rh = rh.drop(columns=duplicate_nonkey_cols)

    merged = lh.merge(
        rh,
        on="fs_alias",
        how="inner",
        validate="one_to_one"
    )

    return merged


# ============================================================
# Load manifest
# ============================================================

manifest = pd.read_csv(MANIFEST)


# ============================================================
# Cortical DKT volume
# ============================================================

cortical_volume = merge_lh_rh(
    TABLE_DIR / "lh_cortical_volume_DKT.csv",
    TABLE_DIR / "rh_cortical_volume_DKT.csv",
)

cortical_volume = add_metadata(cortical_volume, manifest)

out_cortical_volume = FINAL_OUT / "cortical_volume_DKT.csv"
cortical_volume.to_csv(out_cortical_volume, index=False)

print(f"Saved: {out_cortical_volume}")
print(f"Shape: {cortical_volume.shape}")


# ============================================================
# Cortical DKT thickness
# ============================================================

cortical_thickness = merge_lh_rh(
    TABLE_DIR / "lh_cortical_thickness_DKT.csv",
    TABLE_DIR / "rh_cortical_thickness_DKT.csv",
)

cortical_thickness = add_metadata(cortical_thickness, manifest)

out_cortical_thickness = FINAL_OUT / "cortical_thickness_DKT.csv"
cortical_thickness.to_csv(out_cortical_thickness, index=False)

print(f"Saved: {out_cortical_thickness}")
print(f"Shape: {cortical_thickness.shape}")


# ============================================================
# Subcortical ASEG volume
# ============================================================

subcortical_volume = read_fs_table(
    TABLE_DIR / "subcortical_volume_FS_raw.csv"
)

subcortical_volume = add_metadata(subcortical_volume, manifest)

out_subcortical_volume = FINAL_OUT / "subcortical_volume_FS.csv"
subcortical_volume.to_csv(out_subcortical_volume, index=False)

print(f"Saved: {out_subcortical_volume}")
print(f"Shape: {subcortical_volume.shape}")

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
echo "  cortical_volume_DKT.csv"
echo "  cortical_thickness_DKT.csv"
echo "  subcortical_volume_FS.csv"
