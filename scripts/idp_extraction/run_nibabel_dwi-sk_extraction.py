#!/usr/bin/env python3

"""
Extract JHU81 ROI means from TBSS skeletonised 4D diffusion maps.

Inputs:
    stats/all_FA_skeletonised.nii.gz
    stats/all_MD_skeletonised.nii.gz
    stats/all_NDI_skeletonised.nii.gz
    stats/all_ODI_skeletonised.nii.gz
    stats/all_IVF_skeletonised.nii.gz

Subject-volume order:
    All 4D skeletonised files are assumed to share the same subject order.
    This order is reconstructed ONCE from the sorted FA source files:

        FA/*_FA.nii.gz

Outputs:
    skeleton_fa_JHU81.csv
    skeleton_md_JHU81.csv
    skeleton_ndi_JHU81.csv
    skeleton_odi_JHU81.csv
    skeleton_ivf_JHU81.csv

Also saves:
    skeleton_shared_FA_subject_order.csv

Columns:
    mr_id
    study
    src_subject_id
    roi1 ... roi48
"""

from pathlib import Path
import numpy as np
import pandas as pd
import nibabel as nib


# ============================================================
# Paths
# ============================================================

base_dir = Path(
    "/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/output/3_img/diffusion/Full_HARMONY"
)

tbss_dir = base_dir / "tbss_skeleton"
stats_dir = tbss_dir / "stats"

atlas_path = Path(
    "/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/data/atlas/JHU-ICBM-labels-1mm.nii.gz"
)

skeleton_mask_path = stats_dir / "mean_FA_skeleton_mask.nii.gz"

out_dir = Path(
    "/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/output/5_idp/unharmonized"
)
out_dir.mkdir(parents=True, exist_ok=True)


# ============================================================
# Subject-list definitions
# ============================================================

subject_list_paths = {
    "DAM": base_dir / "subj_list_DAM.txt",
    "DES": base_dir / "subj_list_DES.txt",
    "MDD": base_dir / "subj_list_MDD.txt",
    "BANDA": base_dir / "subj_list_BANDA.txt",
}


# ============================================================
# IDP definitions
# ============================================================

idp_configs = {
    "fa": {
        "stats_file": stats_dir / "all_FA_skeletonised.nii.gz",
    },
    "md": {
        "stats_file": stats_dir / "all_MD_skeletonised.nii.gz",
    },
    "ndi": {
        "stats_file": stats_dir / "all_NDI_skeletonised.nii.gz",
    },
    "odi": {
        "stats_file": stats_dir / "all_ODI_skeletonised.nii.gz",
    },
    "ivf": {
        "stats_file": stats_dir / "all_IVF_skeletonised.nii.gz",
    },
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
    if filename.endswith(".nii"):
        return filename[:-4]
    return filename


def parse_fa_mr_id(file_path: Path) -> str:
    """
    Recover mr_id from FA source filename.

    Example:
        NDARXXXX_MR_FA.nii.gz -> NDARXXXX_MR
    """
    stem = remove_nii_gz(file_path.name)

    if not stem.endswith("_FA"):
        raise ValueError(
            f"FA filename does not end with _FA: {file_path.name}"
        )

    return stem[:-3]  # remove "_FA"


def read_subject_list(txt_path: Path) -> list[str]:
    """
    Read mr_id values from subject lists.

    Example:
        NDARAB921RG1_MR.nii.gz -> NDARAB921RG1_MR
    """
    with open(txt_path, "r") as f:
        return [
            remove_nii_gz(line.strip())
            for line in f
            if line.strip()
        ]


def build_study_lookup() -> dict[str, str]:
    """
    Build:
        mr_id -> study label
    """
    study_lookup = {}

    for study_label, txt_path in subject_list_paths.items():
        subject_ids = read_subject_list(txt_path)

        for mr_id in subject_ids:
            if mr_id in study_lookup:
                raise ValueError(
                    f"Duplicate mr_id found across study lists: {mr_id}"
                )
            study_lookup[mr_id] = study_label

    return study_lookup


def load_atlas_and_skeleton_mask():
    """
    Load JHU atlas and FA skeleton mask, verify matching grids,
    and precompute voxel indices for ROI ∩ skeleton.
    """
    print(f"Loading atlas: {atlas_path}")
    atlas_img = nib.load(str(atlas_path))
    atlas_data = atlas_img.get_fdata().astype(np.int32)

    print(f"Loading skeleton mask: {skeleton_mask_path}")
    skel_img = nib.load(str(skeleton_mask_path))
    skel_data = skel_img.get_fdata()

    if atlas_data.shape != skel_data.shape:
        raise ValueError(
            "Atlas and skeleton mask shape mismatch:\n"
            f"  Atlas shape:   {atlas_data.shape}\n"
            f"  Skeleton mask: {skel_data.shape}"
        )

    atlas_shape = atlas_data.shape
    atlas_flat = atlas_data.reshape(-1)
    skel_flat = skel_data.reshape(-1) > 0

    roi_indices = {}

    for roi in roi_labels:
        idx = np.where((atlas_flat == roi) & skel_flat)[0]
        roi_indices[roi] = idx

        if len(idx) == 0:
            print(
                f"[WARNING] ROI {roi} has 0 voxels "
                "after atlas ∩ skeleton masking."
            )

    print(f"Atlas / skeleton shape: {atlas_shape}")
    print(f"ROI labels to extract: {roi_labels[0]}–{roi_labels[-1]}")

    return atlas_shape, roi_indices


def get_sorted_fa_subject_order() -> pd.DataFrame:
    """
    Reconstruct the shared TBSS 4D subject order from sorted FA source files.

    Uses:
        tbss_skeleton/FA/*_FA.nii.gz

    Returns DataFrame with:
        volume_index
        source_file
        mr_id
    """
    fa_folder = tbss_dir / "FA"
    fa_source_files = sorted(fa_folder.glob("*_FA.nii.gz"))

    if len(fa_source_files) == 0:
        raise FileNotFoundError(
            f"No FA source files found in:\n  {fa_folder}\n"
            "Expected files matching: *_FA.nii.gz"
        )

    rows = []

    for i, file_path in enumerate(fa_source_files):
        mr_id = parse_fa_mr_id(file_path)

        rows.append(
            {
                "volume_index": i,
                "source_file": file_path.name,
                "mr_id": mr_id,
            }
        )

    order_df = pd.DataFrame(rows)

    print("Recovered shared subject order from FA source files.")
    print(f"Number of subjects in shared FA order: {len(order_df)}")

    return order_df


def extract_roi_means_from_4d(
    skeletonised_path: Path,
    shared_order_df: pd.DataFrame,
    roi_indices: dict[int, np.ndarray],
    atlas_shape: tuple,
    study_lookup: dict[str, str],
) -> pd.DataFrame:
    """
    Extract ROI means one 3D volume at a time from a 4D skeletonised file.
    Uses the shared FA-derived subject order for all IDPs.
    """
    print(f"Loading 4D skeletonised file: {skeletonised_path}")

    img = nib.load(str(skeletonised_path))

    if len(img.shape) != 4:
        raise ValueError(
            f"Expected 4D image, but got shape {img.shape}: {skeletonised_path}"
        )

    spatial_shape = img.shape[:3]
    n_volumes = img.shape[3]

    if spatial_shape != atlas_shape:
        raise ValueError(
            "Skeletonised file and atlas shape mismatch:\n"
            f"  Skeletonised spatial shape: {spatial_shape}\n"
            f"  Atlas shape:                {atlas_shape}\n"
            f"  File: {skeletonised_path}"
        )

    if n_volumes != len(shared_order_df):
        raise ValueError(
            "Number of 4D volumes does not match number of FA-derived subject-order rows:\n"
            f"  4D volumes:                   {n_volumes}\n"
            f"  Shared FA subject-order rows: {len(shared_order_df)}\n"
            f"  File: {skeletonised_path}"
        )

    rows = []
    unknown_subjects = []

    for i, row in shared_order_df.iterrows():
        mr_id = row["mr_id"]
        study = study_lookup.get(mr_id, "UNKNOWN")
        src_subject_id = mr_id.replace("_MR", "")

        if study == "UNKNOWN":
            unknown_subjects.append(mr_id)

        # Memory-safe: load one 3D volume only
        volume = np.asarray(img.dataobj[..., i], dtype=np.float32)
        volume_flat = volume.reshape(-1)

        out_row = {
            "mr_id": mr_id,
            "study": study,
            "src_subject_id": src_subject_id,
        }

        for roi in roi_labels:
            idx = roi_indices[roi]

            if len(idx) == 0:
                out_row[f"roi{roi}"] = np.nan
                continue

            values = volume_flat[idx]
            values = values[np.isfinite(values)]

            if values.size == 0:
                out_row[f"roi{roi}"] = np.nan
            else:
                out_row[f"roi{roi}"] = float(np.mean(values))

        rows.append(out_row)

        if (i + 1) % 50 == 0 or (i + 1) == n_volumes:
            print(f"  Processed {i + 1}/{n_volumes} volumes")

    if unknown_subjects:
        print(
            f"[WARNING] {len(unknown_subjects)} subjects were not found in the study lists "
            "and were labeled UNKNOWN."
        )

    df = pd.DataFrame(rows)

    ordered_cols = (
        ["mr_id", "study", "src_subject_id"]
        + [f"roi{i}" for i in roi_labels]
    )

    df = df.reindex(columns=ordered_cols)

    return df


# ============================================================
# Main
# ============================================================

def main():

    # --------------------------------------------------------
    # Study lookup
    # --------------------------------------------------------
    study_lookup = build_study_lookup()
    print(f"Loaded study lookup for {len(study_lookup)} subjects.")

    # --------------------------------------------------------
    # Atlas and skeleton ROI indices
    # --------------------------------------------------------
    atlas_shape, roi_indices = load_atlas_and_skeleton_mask()

    # --------------------------------------------------------
    # Shared subject order from FA files
    # --------------------------------------------------------
    shared_order_df = get_sorted_fa_subject_order()

    shared_order_out = out_dir / "skeleton_shared_FA_subject_order.csv"
    shared_order_df.to_csv(shared_order_out, index=False)
    print(f"Saved shared subject order file: {shared_order_out}")

    # --------------------------------------------------------
    # Process each skeletonised IDP using the SAME subject order
    # --------------------------------------------------------
    for output_name, config in idp_configs.items():

        print("\n" + "=" * 90)
        print(f"Processing skeletonised IDP: {output_name.upper()}")
        print("=" * 90)

        skeletonised_path = config["stats_file"]

        if not skeletonised_path.exists():
            print("[WARNING] Missing stats file, skipping:")
            print(f"          {skeletonised_path}")
            continue

        df = extract_roi_means_from_4d(
            skeletonised_path=skeletonised_path,
            shared_order_df=shared_order_df,
            roi_indices=roi_indices,
            atlas_shape=atlas_shape,
            study_lookup=study_lookup,
        )

        out_csv = out_dir / f"skeleton_{output_name}_JHU81.csv"
        df.to_csv(out_csv, index=False)

        print(f"Saved final ROI CSV: {out_csv}")
        print(f"Final shape: {df.shape}")

    print("\nAll skeletonised TBSS ROI extractions completed.")


if __name__ == "__main__":
    main()
