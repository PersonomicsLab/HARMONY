#!/usr/bin/env python3

import os
import glob
import shutil
import numpy as np
import pandas as pd
from fsl import nets

# =========================
# Settings
# =========================

datasets = ["ANXPE", "BANDA", "MDD", "STACT"]

study_map = {
    "ANXPE": "DAM",
    "BANDA": "BANDA",
    "MDD": "MDD",
    "STACT": "DES",
}

lambda_vals = [0.01, 0.05, 0.1, 0.5, 1, 2, 3, 4, 5, 10]

base_dir = "/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/output/4_pre_idp/rfmri_HCP2016FS"
out_dir = "/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/output/4_pre_idp/rfmri_regularization"
os.makedirs(out_dir, exist_ok=True)

# roi_dim, input suffix, output prefix
roi_sets = [
    {
        "roi_dim": 379,
        "suffix": "_HCP2016FS_ts.txt",
        "prefix": "",
    },
    {
        "roi_dim": 190,
        "suffix": "_HCP2016FS_ts_bilat.txt",
        "prefix": "bilat_",
    },
]


# =========================
# Helper functions
# =========================

def load_txt_ts(path, roi_dim):
    """
    Load ROI timeseries and return timepoints x ROIs.

    Your HCP2016FS files are likely:
        ROIs x timepoints

    FSLNets expects:
        timepoints x ROIs
    """

    ts = np.loadtxt(path)

    if ts.ndim != 2:
        raise ValueError(f"{path}: expected 2D matrix, got shape {ts.shape}")

    if ts.shape[0] == roi_dim:
        ts = ts.T
    elif ts.shape[1] == roi_dim:
        pass
    else:
        raise ValueError(
            f"{path}: expected one dimension = {roi_dim}, got shape {ts.shape}"
        )

    return ts


def amp_cols(roi_dim):
    return [f"roi{i}" for i in range(1, roi_dim + 1)]


def matrix_cols(roi_dim):
    return [
        f"roi{i}-roi{j}"
        for i in range(1, roi_dim + 1)
        for j in range(1, roi_dim + 1)
    ]


def save_netmat(netmat, metadata, out_path, cols):
    if netmat.shape[1] != len(cols):
        raise ValueError(
            f"Column mismatch for {out_path}: "
            f"netmat has {netmat.shape[1]} columns, expected {len(cols)}"
        )

    df = pd.DataFrame(netmat, columns=cols)
    df = pd.concat([pd.DataFrame(metadata), df], axis=1)
    df.to_csv(out_path, index=False)

    print(f"Saved {out_path}")
    print(f"Shape: {df.shape}")


def get_files_for_dataset(dir_path, dataset, suffix):
    """
    For MDD, use only first timepoint/session.
    For other datasets, use all matching files.
    """

    if dataset == "MDD":
        pattern = os.path.join(dir_path, f"*_01_MR*{suffix}")
    else:
        pattern = os.path.join(dir_path, f"*{suffix}")

    return sorted(glob.glob(pattern))


# =========================
# Main loop
# =========================

for roi_set in roi_sets:

    roi_dim = roi_set["roi_dim"]
    suffix = roi_set["suffix"]
    prefix = roi_set["prefix"]

    print("\n" + "=" * 80)
    print(f"Processing HCP2016FS ROI dim: {roi_dim}")
    print(f"Input suffix: {suffix}")
    print("=" * 80)

    metadata = []

    tmp_dir = os.path.join(out_dir, f"_tmp_pooled_HCP2016FS_{roi_dim}")

    if os.path.exists(tmp_dir):
        shutil.rmtree(tmp_dir)

    os.makedirs(tmp_dir, exist_ok=True)

    # --------------------------------------------------
    # Pool files across studies
    # --------------------------------------------------

    for dataset in datasets:

        dir_path = os.path.join(base_dir, f"CCF_{dataset}_STG")

        if not os.path.isdir(dir_path):
            print(f"WARNING: missing directory: {dir_path}")
            continue

        files = get_files_for_dataset(dir_path, dataset, suffix)

        print(f"{dataset}: {len(files)} files")

        for f in files:

            filename = os.path.basename(f)

            # Example:
            # NDARAB462FH0_MR_rfMRI_REST_HCP2016FS_ts.txt
            # becomes:
            # NDARAB462FH0_MR_rfMRI_REST
            mr_id = filename.replace(suffix, "")

            # Make temporary filename unique across studies.
            # Keep final suffix as _ts.txt so FSLNets can load consistently.
            tmp_name = f"{dataset}__{mr_id}_ts.txt"
            tmp_path = os.path.join(tmp_dir, tmp_name)

            ts = load_txt_ts(f, roi_dim)
            np.savetxt(tmp_path, ts, fmt="%.8f")

            metadata.append({
                "tmp_file": tmp_name,
                "mr_id": mr_id,
                "source_dataset": dataset,
                "study": study_map[dataset],
            })

    if len(metadata) == 0:
        print(f"No files found for ROI dim {roi_dim}; skipping.")
        continue

    # Match metadata order to FSLNets loading order
    metadata = sorted(metadata, key=lambda x: x["tmp_file"])

    output_metadata = [
        {
            "mr_id": row["mr_id"],
            "source_dataset": row["source_dataset"],
            "study": row["study"],
        }
        for row in metadata
    ]

    print(f"Total pooled subjects: {len(output_metadata)}")
    print("First subject:", output_metadata[0])
    print(f"Temporary pooled dir: {tmp_dir}")

    # TR is not relevant for amp/corr/ridgep here, but nets.load requires it.
    ts_all = nets.load(tmp_dir, 1.0, varnorm=0)

    # --------------------------------------------------
    # Amplitude
    # --------------------------------------------------

    amp_out = os.path.join(out_dir, f"{prefix}amp_HCP2016FS.csv")

    save_netmat(
        nets.netmats(ts_all, "amp"),
        output_metadata,
        amp_out,
        amp_cols(roi_dim),
    )

    # --------------------------------------------------
    # Full correlation
    # --------------------------------------------------

    full_corr_out = os.path.join(out_dir, f"{prefix}full_corr_HCP2016FS.csv")

    save_netmat(
        nets.netmats(ts_all, "corr", True),
        output_metadata,
        full_corr_out,
        matrix_cols(roi_dim),
    )

    # --------------------------------------------------
    # Partial correlation with ridge regularization
    # --------------------------------------------------

    for lam in lambda_vals:

        lam_label = str(lam).replace(".", "p")

        partial_corr_out = os.path.join(
            out_dir,
            f"{prefix}partial_corr_HCP2016FS_lambda{lam_label}.csv",
        )

        save_netmat(
            nets.netmats(ts_all, "ridgep", True, lam),
            output_metadata,
            partial_corr_out,
            matrix_cols(roi_dim),
        )

    print(f"Finished ROI dim {roi_dim}")

print("\nDone.")
PY
