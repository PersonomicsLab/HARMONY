#!/usr/bin/env python3

"""
Extract JHU81 tract ROI means from diffusion maps.

Outputs:
    fa_JHU81.csv
    md_JHU81.csv
    ndi_JHU81.csv
    odi_JHU81.csv
    ivf_JHU81.csv

Columns:
    mr_id
    study
    src_subject_id
    roi1 ... roi48
"""

from pathlib import Path
import re
import numpy as np
import pandas as pd
import nibabel as nib
from typing import Optional


# ============================================================
# Paths
# ============================================================

base_dir = Path(
    "/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/output/3_img/diffusion/Full_HARMONY"
)

tbss_dir = base_dir / "tbss_skeleton"

# Atlas for FA / MD maps
atlas_fa_md = Path(
    "/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/data/atlas/JHU-ICBM-labels-1.5mm.nii.gz"
)

# Atlas for NODDI-derived maps: NDI / ODI / IVF
atlas_noddi = Path(
    "/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/data/atlas/JHU-ICBM-labels-NODDI-space.nii.gz"
)

out_dir = Path(
    "/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/output/5_idp/unharmonized"
)
out_dir.mkdir(parents=True, exist_ok=True)


# ============================================================
# Study definitions
# ============================================================

studies = ["ANXPE", "STACT", "MDD", "BANDA"]

label_map = {
    "ANXPE": "DAM",
    "STACT": "DES",
    "MDD": "MDD",
    "BANDA": "BANDA",
}

# Subject-list filenames use final labels DAM / DES / MDD / BANDA
subject_list_paths = {
    "ANXPE": base_dir / "subj_list_DAM.txt",
    "STACT": base_dir / "subj_list_DES.txt",
    "MDD": base_dir / "subj_list_MDD.txt",
    "BANDA": base_dir / "subj_list_BANDA.txt",
}


# ============================================================
# IDP definitions
# Folder name -> final output file name stem
# ============================================================

idp_map = {
    "FA": "fa",
    "MD": "md",
    "NDI": "ndi",
    "ODI": "odi",
    "IVF": "ivf",
}

# Which atlas to use for each IDP
atlas_paths = {
    "FA": atlas_fa_md,
    "MD": atlas_fa_md,
    "NDI": atlas_noddi,
    "ODI": atlas_noddi,
    "IVF": atlas_noddi,
}


# ============================================================
# ROI labels
# ============================================================

roi_labels = np.arange(1, 49)  # JHU labels 1..48


# ============================================================
# Helper functions
# ============================================================

def remove_nii_gz(filename: str) -> str:
    """Remove .nii.gz or .nii extension."""
    if filename.endswith(".nii.gz"):
        return filename[:-7]
    elif filename.endswith(".nii"):
        return filename[:-4]
    return filename


def read_subject_list(txt_path: Path) -> list[str]:
    """
    Read subject filenames from list and remove .nii.gz / .nii extension
    so they match the extracted mr_id format.
    """
    with open(txt_path, "r") as f:
        subjects = [
            remove_nii_gz(line.strip())
            for line in f
            if line.strip()
        ]
    return subjects


def subject_matches_file(subject_id: str, basename_no_ext: str) -> bool:
    """
    Flexible matching between subject list entry and NIfTI filename.

    Matches if:
      - filename starts with subject_id
      - subject_id appears as a distinct substring in filename
    """
    if basename_no_ext.startswith(subject_id):
        return True

    pattern = rf"(^|[_\-]){re.escape(subject_id)}($|[_\-])"
    return re.search(pattern, basename_no_ext) is not None


def find_subject_file(
    idp_folder: Path,
    subject_id: str,
    idp_folder_name: str,
) -> Optional[Path]:
    """
    Find one NIfTI file in idp_folder corresponding to subject_id.

    Special handling:
      - If multiple candidate FA files are found, prioritize the candidate
        whose filename contains 'FA'.
    """
    candidates = []

    for nii_file in idp_folder.rglob("*.nii.gz"):
        mr_id = remove_nii_gz(nii_file.name)
        if subject_matches_file(subject_id, mr_id):
            candidates.append(nii_file)

    for nii_file in idp_folder.rglob("*.nii"):
        mr_id = remove_nii_gz(nii_file.name)
        if subject_matches_file(subject_id, mr_id):
            candidates.append(nii_file)

    # Remove duplicates and sort
    candidates = sorted(set(candidates))

    if len(candidates) == 0:
        return None

    if len(candidates) == 1:
        return candidates[0]

    # --------------------------------------------------------
    # Special rule for FA:
    # If multiple matches exist, use the file containing "FA"
    # --------------------------------------------------------
    if idp_folder_name == "FA":
        fa_candidates = [
            c for c in candidates
            if c.name.endswith("_FA.nii.gz")
        ]

        if len(fa_candidates) == 1:
            print(
                f"  [WARNING] Multiple files found for {subject_id} in FA. "
                f"Using exact _FA.nii.gz match:\n    {fa_candidates[0]}"
            )
            return fa_candidates[0]

        elif len(fa_candidates) > 1:
            print(
                f"  [WARNING] Multiple files ending with _FA.nii.gz found for {subject_id}. "
                f"Using first exact FA match:\n    {fa_candidates[0]}"
            )
            return fa_candidates[0]

    # --------------------------------------------------------
    # Fallback for non-FA or unresolved duplicate cases
    # --------------------------------------------------------
    print(
        f"  [WARNING] Multiple files found for {subject_id} in {idp_folder.name}. "
        f"Using first match:\n    {candidates[0]}"
    )

    return candidates[0]


def load_atlas(atlas_path: Path):
    """
    Load atlas and return shape + flattened data.
    """
    print(f"Loading atlas: {atlas_path}")

    atlas_img = nib.load(str(atlas_path))
    atlas_data = atlas_img.get_fdata().astype(np.int32)

    atlas_shape = atlas_data.shape
    atlas_flat = atlas_data.reshape(-1)

    print(f"Atlas shape: {atlas_shape}")
    print(f"ROI labels to extract: {roi_labels[0]}–{roi_labels[-1]}")

    return atlas_shape, atlas_flat


def extract_roi_means(
    img_path: Path,
    atlas_shape: tuple,
    atlas_flat: np.ndarray,
) -> dict:
    """
    Extract mean value for each JHU ROI from one image.

    Since these are maps, zero-valued voxels are ignored,
    so the mean reflects voxels within each atlas ROI.
    """
    img = nib.load(str(img_path))
    data = img.get_fdata()

    if data.shape != atlas_shape:
        raise ValueError(
            f"Shape mismatch:\n"
            f"  Image: {img_path}\n"
            f"  Image shape: {data.shape}\n"
            f"  Atlas shape: {atlas_shape}"
        )

    data_flat = data.reshape(-1)

    roi_means = {}

    for roi in roi_labels:
        roi_mask = (
            (atlas_flat == roi)
            & np.isfinite(data_flat)
            & (data_flat != 0)
        )

        values = data_flat[roi_mask]

        if values.size == 0:
            roi_means[f"roi{roi}"] = np.nan
        else:
            roi_means[f"roi{roi}"] = float(np.mean(values))

    return roi_means


# ============================================================
# Main extraction loop
# ============================================================

for idp_folder_name, output_name in idp_map.items():

    print("\n" + "=" * 80)
    print(f"Processing IDP: {idp_folder_name}")
    print("=" * 80)

    idp_folder = tbss_dir / idp_folder_name

    if not idp_folder.exists():
        print(f"[WARNING] Folder does not exist, skipping: {idp_folder}")
        continue

    # --------------------------------------------------------
    # Load the correct atlas for this IDP
    # --------------------------------------------------------
    atlas_path = atlas_paths[idp_folder_name]

    if not atlas_path.exists():
        print(f"[ERROR] Atlas does not exist, skipping {idp_folder_name}:")
        print(f"        {atlas_path}")
        continue

    atlas_shape, atlas_flat = load_atlas(atlas_path)

    all_rows = []
    missing_files = []

    for study in studies:

        final_study_label = label_map[study]
        subj_list_path = subject_list_paths[study]

        print(f"\nStudy: {study} -> {final_study_label}")
        print(f"Subject list: {subj_list_path}")

        subjects = read_subject_list(subj_list_path)
        print(f"Number of subjects in list: {len(subjects)}")

        for i, subject_id in enumerate(subjects, start=1):

            img_path = find_subject_file(
                idp_folder=idp_folder,
                subject_id=subject_id,
                idp_folder_name=idp_folder_name,
            )

            if img_path is None:
                missing_files.append(
                    {
                        "idp": idp_folder_name,
                        "study": final_study_label,
                        "subject_id_from_list": subject_id,
                        "reason": "file_not_found",
                    }
                )
                continue

            mr_id = remove_nii_gz(img_path.name)
            src_subject_id = mr_id.replace("_MR", "")

            try:
                roi_values = extract_roi_means(
                    img_path=img_path,
                    atlas_shape=atlas_shape,
                    atlas_flat=atlas_flat,
                )

            except Exception as e:
                print(f"  [ERROR] Failed to process: {img_path}")
                print(f"          {e}")

                missing_files.append(
                    {
                        "idp": idp_folder_name,
                        "study": final_study_label,
                        "subject_id_from_list": subject_id,
                        "reason": str(e),
                    }
                )
                continue

            row = {
                "mr_id": mr_id,
                "study": final_study_label,
                "src_subject_id": src_subject_id,
            }
            row.update(roi_values)

            all_rows.append(row)

            if i % 50 == 0:
                print(f"  Processed {i}/{len(subjects)} subjects for {final_study_label}")

    # --------------------------------------------------------
    # Save mega CSV for this IDP
    # --------------------------------------------------------

    df = pd.DataFrame(all_rows)

    ordered_cols = (
        ["mr_id", "study", "src_subject_id"]
        + [f"roi{i}" for i in roi_labels]
    )

    df = df.reindex(columns=ordered_cols)

    out_mega_csv = out_dir / f"{output_name}_JHU81.csv"
    df.to_csv(out_mega_csv, index=False)

    print(f"\nSaved: {out_mega_csv}")
    print(f"Final shape: {df.shape}")

    # --------------------------------------------------------
    # Save missing file report for this IDP
    # --------------------------------------------------------

    if missing_files:
        missing_df = pd.DataFrame(missing_files)
        missing_out = out_dir / f"{output_name}_JHU81_missing_files.csv"
        missing_df.to_csv(missing_out, index=False)

        print(f"[WARNING] Missing/unprocessed files: {len(missing_df)}")
        print(f"Missing-file report saved: {missing_out}")
    else:
        print("No missing files detected.")


print("\nAll extraction jobs completed.")
